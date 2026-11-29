// ift_mpi.cpp
// -----------------------------------------------------------------------------
// Driver da Partitioned IFT (PIFT) em memoria distribuida com MPI.
//
//   1. Topologia cartesiana (MPI_Cart_create). Decomposicao em BLOCOS
//      (MPI_Dims_create, 2D/3D) ou em FATIAS (todos os processos no eixo mais
//      lento), selecionada por --decomp block|slab.
//   2. Distribuicao: o rank 0 constroi/le a entrada global e envia a cada processo
//      APENAS o seu bloco do gradiente (MPI_Type_create_subarray). As sementes sao
//      difundidas (MPI_Bcast) e cada processo filtra as que caem no seu bloco. Os
//      demais processos nunca alocam a imagem inteira.
//   3. Fase local: IFT do bloco, sem comunicacao.
//   4. Rodadas de fronteira: cada processo troca com os vizinhos um registro
//      (custo, raiz, rotulo) por voxel de borda - UMA mensagem por face, com tipo
//      derivado MPI_Type_create_struct - via MPI_Isend/MPI_Irecv. Voxels de borda
//      que recebem caminho mais barato semeiam uma DIFT local. Termino global com
//      MPI_Allreduce(MPI_LOR).
//   5. --verify: reune C e L no rank 0 (subarray) e compara com a IFT sequencial.
//
// Metricas: tempo total e por fase (local / troca / DIFT / allreduce), rodadas,
// fracao reprocessada, desbalanceamento de trabalho (max/media), volume e numero
// de mensagens, memoria persistente por processo e numero de nos fisicos usados.
//
// Uso: mpirun -np P ./bin/ift_mpi <watershed|edt> <nx> <ny> [nz] [nseeds] [rngseed]
//              [--decomp block|slab] [--seeds uniform|cluster] [--input f.raw]
//              [--verify] [--csv] [--hosts] [--tag t]
// -----------------------------------------------------------------------------
#include <mpi.h>
#include <cstddef>
#include <cstdio>
#include <cstring>
#include <cstdlib>
#include <set>
#include <string>
#include <vector>
#include "grid.hpp"
#include "dial_queue.hpp"
#include "ift.hpp"
#include "operators.hpp"
#include "partition.hpp"
#include "problem.hpp"
#include "common.hpp"
#include "io.hpp"

using namespace ift;

enum { TAG_FACE = 10, TAG_GRAD = 50, TAG_GC = 60, TAG_GL = 61 };

// Tipo MPI do registro de fronteira (custo, raiz, rotulo).
static MPI_Datatype makeBorderType() {
    int          bl[3]   = {1, 1, 1};
    MPI_Aint     disp[3] = {(MPI_Aint)offsetof(BorderRec, c),
                            (MPI_Aint)offsetof(BorderRec, r),
                            (MPI_Aint)offsetof(BorderRec, l)};
    MPI_Datatype ty[3]   = {MPI_INT64_T, MPI_INT64_T, MPI_INT32_T};
    MPI_Datatype st, rs;
    MPI_Type_create_struct(3, bl, disp, ty, &st);
    MPI_Type_create_resized(st, 0, (MPI_Aint)sizeof(BorderRec), &rs);
    MPI_Type_commit(&rs);
    MPI_Type_free(&st);
    return rs;
}

// Tipo MPI que descreve o bloco (origin, gl) dentro do volume global gg.
// Ordem C com x variando mais rapido -> sizes = {nz, ny, nx}.
static MPI_Datatype makeBlockType(const Grid& gg, const int origin[3], const Grid& gl,
                                  MPI_Datatype base) {
    int sizes[3] = {gg.dims[2], gg.dims[1], gg.dims[0]};
    int sub[3]   = {gl.dims[2], gl.dims[1], gl.dims[0]};
    int st[3]    = {origin[2],  origin[1],  origin[0]};
    MPI_Datatype t;
    MPI_Type_create_subarray(3, sizes, sub, st, MPI_ORDER_C, base, &t);
    MPI_Type_commit(&t);
    return t;
}

// Copia um bloco local para dentro de um volume global (usado pelo proprio rank 0).
template <class T>
static void copyBlockIn(std::vector<T>& global, const Grid& gg, const std::vector<T>& local,
                        const Grid& gl, const int o[3]) {
    for (int z = 0; z < gl.dims[2]; ++z)
    for (int y = 0; y < gl.dims[1]; ++y)
    for (int x = 0; x < gl.dims[0]; ++x)
        global[(size_t)gg.idx(o[0]+x, o[1]+y, o[2]+z)] = local[(size_t)gl.idx(x, y, z)];
}

int main(int argc, char** argv) {
    MPI_Init(&argc, &argv);
    int wrank, nproc;
    MPI_Comm_rank(MPI_COMM_WORLD, &wrank);
    MPI_Comm_size(MPI_COMM_WORLD, &nproc);

    Options o;
    std::string err;
    if (!parseOptions(argc, argv, o, err)) {
        if (wrank == 0)
            std::fprintf(stderr, "erro: %s\nuso: mpirun -np P %s %s\n", err.c_str(), argv[0], usageText());
        MPI_Finalize();
        return 1;
    }
    Grid gg(o.nx, o.ny, o.nz);
    const int ndim = gg.ndim;

    // --------------------- topologia cartesiana ------------------------------
    int pdim[3] = {1, 1, 1};
    if (o.decomp == "slab") {
        slabProcGrid(nproc, ndim, pdim);
    } else {
        int pd[3] = {0, 0, 0};
        MPI_Dims_create(nproc, ndim, pd);
        for (int d = 0; d < ndim; ++d) pdim[d] = pd[d];
    }
    if (!procGridFits(gg, pdim)) {
        if (wrank == 0)
            std::fprintf(stderr, "erro: grade de processos %dx%dx%d nao cabe em %dx%dx%d\n",
                         pdim[0], pdim[1], pdim[2], gg.dims[0], gg.dims[1], gg.dims[2]);
        MPI_Finalize();
        return 1;
    }
    int periods[3] = {0, 0, 0};
    MPI_Comm cart;
    MPI_Cart_create(MPI_COMM_WORLD, 3, pdim, periods, /*reorder=*/1, &cart);
    int rank;
    MPI_Comm_rank(cart, &rank);
    int pcoord[3] = {0, 0, 0};
    MPI_Cart_coords(cart, rank, 3, pcoord);

    // ----------------------- mapeamento em nos -------------------------------
    char host[MPI_MAX_PROCESSOR_NAME];
    std::memset(host, 0, sizeof host);
    int hlen = 0;
    MPI_Get_processor_name(host, &hlen);
    std::vector<char> allHosts(rank == 0 ? (size_t)nproc * MPI_MAX_PROCESSOR_NAME : 1);
    MPI_Gather(host, MPI_MAX_PROCESSOR_NAME, MPI_CHAR,
               allHosts.data(), MPI_MAX_PROCESSOR_NAME, MPI_CHAR, 0, cart);
    int nodes = 1;
    if (rank == 0) {
        std::set<std::string> uniq;
        for (int r = 0; r < nproc; ++r) {
            std::string h(&allHosts[(size_t)r * MPI_MAX_PROCESSOR_NAME]);
            uniq.insert(h);
            if (o.hosts) {
                int c[3]; MPI_Cart_coords(cart, r, 3, c);
                std::printf("[mpi] rank %d (bloco %d,%d,%d) -> %s\n", r, c[0], c[1], c[2], h.c_str());
            }
        }
        nodes = (int)uniq.size();
    }

    // ------------------- construcao e distribuicao da entrada ----------------
    double ts0 = MPI_Wtime();
    int origin[3];
    Grid gl = blockGrid(gg, pdim, pcoord, origin);

    Problem prob;                    // so o rank 0 preenche
    int ok = 1;
    if (rank == 0) {
        if (!buildProblem(o, prob, err)) {
            std::fprintf(stderr, "erro: %s\n", err.c_str());
            ok = 0;
        }
    }
    MPI_Bcast(&ok, 1, MPI_INT, 0, cart);
    if (!ok) { MPI_Comm_free(&cart); MPI_Finalize(); return 1; }

    // sementes globais: (indice, rotulo, handicap) -> Bcast
    long long nseedsAll = (rank == 0) ? (long long)prob.seeds.size() : 0;
    MPI_Bcast(&nseedsAll, 1, MPI_LONG_LONG, 0, cart);
    std::vector<int64_t> seedBuf((size_t)nseedsAll * 3);
    if (rank == 0)
        for (size_t i = 0; i < prob.seeds.size(); ++i) {
            seedBuf[3*i] = prob.seeds[i].at;
            seedBuf[3*i+1] = prob.seeds[i].label;
            seedBuf[3*i+2] = prob.seeds[i].handicap;
        }
    if (nseedsAll > 0)
        MPI_Bcast(seedBuf.data(), (int)seedBuf.size(), MPI_INT64_T, 0, cart);
    std::vector<Seed> localSeeds;
    for (long long i = 0; i < nseedsAll; ++i) {
        int x, y, z; gg.coord(seedBuf[3*i], x, y, z);
        if (x >= origin[0] && x < origin[0]+gl.dims[0] &&
            y >= origin[1] && y < origin[1]+gl.dims[1] &&
            z >= origin[2] && z < origin[2]+gl.dims[2])
            localSeeds.push_back(Seed{ gl.idx(x-origin[0], y-origin[1], z-origin[2]),
                                       (int32_t)seedBuf[3*i+1], (Cost)seedBuf[3*i+2] });
    }
    seedBuf.clear(); seedBuf.shrink_to_fit();

    // gradiente: rank 0 envia a cada processo so o seu bloco
    Cost maxgrad = (o.op == Operator::WATERSHED) ? 255 : 0;
    std::vector<int32_t> localGrad;
    if (o.op == Operator::WATERSHED) {
        localGrad.resize((size_t)gl.size());
        if (rank == 0) {
            for (int r = 0; r < nproc; ++r) {
                int c[3], ro[3];
                MPI_Cart_coords(cart, r, 3, c);
                Grid rg = blockGrid(gg, pdim, c, ro);
                if (r == 0) {
                    for (int z = 0; z < rg.dims[2]; ++z)
                    for (int y = 0; y < rg.dims[1]; ++y)
                    for (int x = 0; x < rg.dims[0]; ++x)
                        localGrad[(size_t)rg.idx(x,y,z)] =
                            prob.grad[(size_t)gg.idx(ro[0]+x, ro[1]+y, ro[2]+z)];
                    continue;
                }
                MPI_Datatype t = makeBlockType(gg, ro, rg, MPI_INT32_T);
                MPI_Send(prob.grad.data(), 1, t, r, TAG_GRAD, cart);
                MPI_Type_free(&t);
            }
            if (!o.verify && o.dump.empty()) { prob.grad.clear(); prob.grad.shrink_to_fit(); }
        } else {
            MPI_Recv(localGrad.data(), (int)gl.size(), MPI_INT32_T, 0, TAG_GRAD, cart,
                     MPI_STATUS_IGNORE);
        }
    }
    double setupTime = MPI_Wtime() - ts0;

    CostModel cost = makeCost(o.op, gg, localGrad.empty() ? nullptr : localGrad.data(),
                              maxgrad, origin[0], origin[1], origin[2]);
    Maps m; m.alloc(gl);
    DialQueue q(cost.cmax());
    MPI_Datatype borderT = makeBorderType();

    int nbLo[3], nbHi[3];
    for (int d = 0; d < 3; ++d) MPI_Cart_shift(cart, d, 1, &nbLo[d], &nbHi[d]);

    std::vector<BorderRec> sendB[3][2], recvB[3][2];
    for (int d = 0; d < 3; ++d)
        for (int s = 0; s < 2; ++s) {
            sendB[d][s].resize((size_t)faceSize(gl, d));
            recvB[d][s].resize((size_t)faceSize(gl, d));
        }

    // ------------------------ FASE LOCAL -------------------------------------
    MPI_Barrier(cart);
    double t0 = MPI_Wtime();
    Index workLocal = iftRun(m, cost, q, localSeeds);
    double tLocal = MPI_Wtime() - t0;

    // --------------------- RODADAS DE FRONTEIRA ------------------------------
    double tComm = 0, tDift = 0, tReduce = 0;
    long long commBytes = 0, msgs = 0;
    Index reprocessed = 0;
    int rounds = 0;
    std::vector<MPI_Request> reqs;
    reqs.reserve(12);

    while (true) {
        double ta = MPI_Wtime();
        reqs.clear();
        for (int d = 0; d < 3; ++d) {
            int fs = faceSize(gl, d);
            for (int side = 0; side < 2; ++side) {
                int nb = side == 0 ? nbLo[d] : nbHi[d];
                if (nb == MPI_PROC_NULL) continue;
                packFace(m, d, side, sendB[d][side]);
                MPI_Request rq;
                MPI_Irecv(recvB[d][side].data(), fs, borderT, nb, TAG_FACE, cart, &rq);
                reqs.push_back(rq);
                MPI_Isend(sendB[d][side].data(), fs, borderT, nb, TAG_FACE, cart, &rq);
                reqs.push_back(rq);
                commBytes += (long long)fs * (long long)sizeof(BorderRec);
                ++msgs;
            }
        }
        if (!reqs.empty()) MPI_Waitall((int)reqs.size(), reqs.data(), MPI_STATUSES_IGNORE);
        double tb = MPI_Wtime();

        int improved = 0;
        for (int d = 0; d < 3; ++d)
            for (int side = 0; side < 2; ++side) {
                int nb = side == 0 ? nbLo[d] : nbHi[d];
                if (nb == MPI_PROC_NULL) continue;
                improved += relaxFace(m, cost, q, d, side, recvB[d][side]);
            }
        reprocessed += propagate(m, cost, q);       // DIFT: so a regiao afetada
        ++rounds;
        double tc = MPI_Wtime();

        int localChanged = improved > 0 ? 1 : 0, globalChanged = 0;
        MPI_Allreduce(&localChanged, &globalChanged, 1, MPI_INT, MPI_LOR, cart);
        double td = MPI_Wtime();
        tComm += tb - ta; tDift += tc - tb; tReduce += td - tc;
        if (!globalChanged) break;
    }
    double total = MPI_Wtime() - t0;

    // ----------------------------- metricas ----------------------------------
    double tl[5] = {total, tLocal, tComm, tDift, tReduce}, tmax[5] = {0};
    MPI_Reduce(tl, tmax, 5, MPI_DOUBLE, MPI_MAX, 0, cart);
    long long work = (long long)(workLocal + reprocessed);
    long long workMax = 0, workSum = 0, reprocSum = 0, commSum = 0, msgSum = 0;
    long long lr = (long long)reprocessed;
    MPI_Reduce(&work, &workMax, 1, MPI_LONG_LONG, MPI_MAX, 0, cart);
    MPI_Reduce(&work, &workSum, 1, MPI_LONG_LONG, MPI_SUM, 0, cart);
    MPI_Reduce(&lr, &reprocSum, 1, MPI_LONG_LONG, MPI_SUM, 0, cart);
    MPI_Reduce(&commBytes, &commSum, 1, MPI_LONG_LONG, MPI_SUM, 0, cart);
    MPI_Reduce(&msgs, &msgSum, 1, MPI_LONG_LONG, MPI_SUM, 0, cart);
    double memMiB = (double)gl.size() *
        (sizeof(Cost) + 2 * sizeof(Index) + sizeof(int32_t) + (localGrad.empty() ? 0 : sizeof(int32_t)))
        / (1024.0 * 1024.0);
    double memMax = 0, setupMax = 0;
    MPI_Reduce(&memMiB, &memMax, 1, MPI_DOUBLE, MPI_MAX, 0, cart);
    MPI_Reduce(&setupTime, &setupMax, 1, MPI_DOUBLE, MPI_MAX, 0, cart);

    double reprocFrac = (double)reprocSum / (double)gg.size();
    double imbalance = (workSum > 0) ? (double)workMax / ((double)workSum / nproc) : 1.0;
    if (rank == 0) {
        std::printf("[mpi] op=%s fonte=%s dims=%dx%dx%d proc=%d nos=%d decomp=%s grade_proc=%dx%dx%d seeds=%lld (%s)\n",
                    opName(o.op), prob.source.c_str(), gg.dims[0], gg.dims[1], gg.dims[2], nproc, nodes,
                    o.decomp.c_str(), pdim[0], pdim[1], pdim[2], nseedsAll, o.seedMode.c_str());
        std::printf("[mpi] tempo=%.3f ms  (local=%.3f troca=%.3f dift=%.3f allreduce=%.3f)  preparo=%.3f ms\n",
                    tmax[0]*1e3, tmax[1]*1e3, tmax[2]*1e3, tmax[3]*1e3, tmax[4]*1e3, setupMax*1e3);
        std::printf("[mpi] rodadas=%d  reprocessados=%lld (%.2fx da imagem)  desbalanceamento=%.2f\n",
                    rounds, reprocSum, reprocFrac, imbalance);
        std::printf("[mpi] comunicacao=%.2f KiB em %lld mensagens  memoria_max/proc=%.2f MiB\n",
                    commSum / 1024.0, msgSum, memMax);
    }

    // --------------------------- verificacao ---------------------------------
    std::string verifyStr = "-";
    double agree = -1;
    int exitCode = 0;
    if (o.verify || !o.dump.empty()) {
        std::vector<Cost> gC;
        std::vector<int32_t> gL;
        if (rank == 0) {
            gC.assign((size_t)gg.size(), COST_INF);
            gL.assign((size_t)gg.size(), -1);
            copyBlockIn(gC, gg, m.C, gl, origin);
            copyBlockIn(gL, gg, m.L, gl, origin);
            for (int r = 1; r < nproc; ++r) {
                int c[3], ro[3];
                MPI_Cart_coords(cart, r, 3, c);
                Grid rg = blockGrid(gg, pdim, c, ro);
                MPI_Datatype tc = makeBlockType(gg, ro, rg, MPI_INT64_T);
                MPI_Datatype tlb = makeBlockType(gg, ro, rg, MPI_INT32_T);
                MPI_Recv(gC.data(), 1, tc, r, TAG_GC, cart, MPI_STATUS_IGNORE);
                MPI_Recv(gL.data(), 1, tlb, r, TAG_GL, cart, MPI_STATUS_IGNORE);
                MPI_Type_free(&tc); MPI_Type_free(&tlb);
            }
            if (!o.dump.empty()) {
                if (!(dumpSlices(o.dump, gg, gC, gL, prob.grad) && dumpSeeds(o.dump, gg, prob.seeds, prob.grad)))
                    std::fprintf(stderr, "[mpi] ERRO ao gravar imagens em %s_*\n", o.dump.c_str());
                else std::printf("[mpi] imagens -> %s_{cost.pgm,labels.ppm,seeds.ppm%s}\n", o.dump.c_str(),
                            prob.grad.empty() ? "" : ",input.pgm");
            }
          if (o.verify) {
            CostModel gcm = makeCost(o.op, gg, prob.grad.empty() ? nullptr : prob.grad.data(), maxgrad);
            Maps ms; ms.alloc(gg);
            DialQueue gq(gcm.cmax());
            iftRun(ms, gcm, gq, prob.seeds);
            uint64_t hs = costChecksum(ms.C), hp = costChecksum(gC);
            agree = labelAgreement(ms.L, gL);
            long long ndiff = 0;
            for (size_t i = 0; i < gC.size(); ++i) if (gC[i] != ms.C[i]) ++ndiff;
            double diffFrac = (double)ndiff / (double)gC.size();
            if (hs == hp) verifyStr = "ok";
            else verifyStr = "FAIL";
            if (o.op == Operator::EDT) {
                std::vector<Cost> E = exactSquaredEDT(gg, prob.seeds);
                EdtError es = edtError(ms.C, E), ep = edtError(gC, E);
                if (hs != hp && edtAcceptable(es, ep, gg.size())) verifyStr = "approx";
                std::printf("[mpi] EDT vs exata: seq erra %lld voxels (max %.3f), mpi erra %lld (max %.3f); "
                            "mpi difere do seq em %lld voxels (%.4f%%)\n",
                            es.wrong, es.maxErr, ep.wrong, ep.maxErr, ndiff, 100.0 * diffFrac);
            }
            if (verifyStr == "FAIL") exitCode = 2;
            std::printf("[mpi] VERIFICACAO: checksum_seq=%llu checksum_mpi=%llu -> %s  rotulos_concordantes=%.4f\n",
                        (unsigned long long)hs, (unsigned long long)hp,
                        verifyStr == "ok" ? "MAPA DE CUSTOS IDENTICO" :
                        verifyStr == "approx" ? "EDT APROXIMADA (tao precisa quanto a seq. vs EDT exata)" : "DIFERENTE!", agree);
          }
        } else {
            MPI_Send(m.C.data(), (int)m.C.size(), MPI_INT64_T, 0, TAG_GC, cart);
            MPI_Send(m.L.data(), (int)m.L.size(), MPI_INT32_T, 0, TAG_GL, cart);
        }
    }

    if (rank == 0 && o.csv) {
        char agreeS[32];
        if (agree < 0) std::snprintf(agreeS, sizeof agreeS, "-");
        else std::snprintf(agreeS, sizeof agreeS, "%.4f", agree);
        std::printf("CSVH,%s\n", csvHeader());
        std::printf("CSV,%s,%s,%s,%d,%d,%d,%lld,%s,%s,%d,%d,%dx%dx%d,"
                    "%.3f,%.3f,%.3f,%.3f,%.3f,%d,%.4f,%.3f,%.2f,%lld,%.2f,%s,%s,%.3f\n",
                    o.tag.c_str(), opName(o.op), prob.source.c_str(),
                    gg.dims[0], gg.dims[1], gg.dims[2], nseedsAll, o.seedMode.c_str(),
                    o.decomp.c_str(), nproc, nodes, pdim[0], pdim[1], pdim[2],
                    tmax[0]*1e3, tmax[1]*1e3, tmax[2]*1e3, tmax[3]*1e3, tmax[4]*1e3,
                    rounds, reprocFrac, imbalance, commSum / 1024.0, msgSum, memMax,
                    verifyStr.c_str(), agreeS, setupMax*1e3);
    }

    MPI_Type_free(&borderT);
    MPI_Comm_free(&cart);
    MPI_Finalize();
    return exitCode;
}
