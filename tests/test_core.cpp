// test_core.cpp
// -----------------------------------------------------------------------------
// Testes unitarios do nucleo: fila de Dial, vizinhanca e uma IFT pequena cujo
// resultado da para conferir na mao.
// -----------------------------------------------------------------------------
#include <cstdio>
#include <cassert>
#include <vector>
#include "grid.hpp"
#include "dial_queue.hpp"
#include "ift.hpp"
#include "operators.hpp"
#include "common.hpp"

using namespace ift;

static int failures = 0;
#define CHECK(cond, msg) do { if(!(cond)){ std::printf("  FALHOU: %s\n", msg); ++failures; } \
                              else { std::printf("  ok: %s\n", msg); } } while(0)

// A fila de Dial deve devolver os nos em ordem de custo crescente.
static void test_dial() {
    std::printf("[test] fila de Dial\n");
    DialQueue q(10);
    q.push(100, 5); q.push(200, 1); q.push(300, 5); q.push(400, 0);
    CHECK(q.pop() == 400 && q.lastCost() == 0, "menor custo (0) sai primeiro");
    CHECK(q.pop() == 200 && q.lastCost() == 1, "custo 1 em seguida");
    Index a = q.pop(); Cost ca = q.lastCost();
    Index b = q.pop(); Cost cb = q.lastCost();
    CHECK(ca == 5 && cb == 5 && ((a==100&&b==300)||(a==300&&b==100)), "dois de custo 5");
    CHECK(q.empty(), "fila vazia no fim");
}

// 4-vizinhanca no canto de uma grade 2D tem exatamente 2 vizinhos.
static void test_neighbors() {
    std::printf("[test] vizinhanca\n");
    Grid g(3, 3, 1);
    Index nb[6]; int nc[6][3];
    CHECK(neighbors(g, g.idx(0,0), nb, nc) == 2, "canto 2D tem 2 vizinhos");
    CHECK(neighbors(g, g.idx(1,1), nb, nc) == 4, "centro 2D tem 4 vizinhos");
    Grid g3(3,3,3);
    CHECK(neighbors(g3, g3.idx(1,1,1), nb, nc) == 6, "centro 3D tem 6 vizinhos");
}

// EDT a partir de uma unica semente no canto: custo = dist^2 ate o canto.
static void test_edt_single_seed() {
    std::printf("[test] EDT com uma semente\n");
    Grid g(4, 1, 1);                                  // linha de 4 voxels
    CostModel cost = makeCost(Operator::EDT, g, nullptr, 0);
    Maps m; m.alloc(g);
    DialQueue q(cost.cmax());
    std::vector<Seed> seeds = { Seed{ g.idx(0,0), 1, 0 } };
    iftRun(m, cost, q, seeds);
    CHECK(m.C[g.idx(0,0)] == 0, "C(0)=0");
    CHECK(m.C[g.idx(1,0)] == 1, "C(1)=1");
    CHECK(m.C[g.idx(2,0)] == 4, "C(2)=4");
    CHECK(m.C[g.idx(3,0)] == 9, "C(3)=9");
}

// Watershed por marcadores (fmax): gradiente baixo nas bacias e alto numa crista
// central. Cada bacia fica com o rotulo da sua semente; na crista, onde os custos
// EMPATAM, o desempate deterministico (menor indice de raiz) decide o rotulo.
static void test_watershed_ridge() {
    std::printf("[test] watershed com crista central\n");
    Grid g(5, 1, 1);
    std::vector<int32_t> grad = {0, 2, 9, 2, 0};      // crista (9) no voxel central
    CostModel cost = makeCost(Operator::WATERSHED, g, grad.data(), 255);
    Maps m; m.alloc(g);
    DialQueue q(cost.cmax());
    // semente esquerda = idx 0 (raiz menor), semente direita = idx 4
    std::vector<Seed> seeds = { Seed{g.idx(0,0),1,0}, Seed{g.idx(4,0),2,0} };
    iftRun(m, cost, q, seeds);
    CHECK(m.L[g.idx(1,0)] == 1, "bacia esquerda -> semente 1");
    CHECK(m.L[g.idx(3,0)] == 2, "bacia direita -> semente 2");
    CHECK(m.C[g.idx(2,0)] == 9, "custo na crista = 9 (fmax)");
    CHECK(m.L[g.idx(2,0)] == 1, "empate na crista resolvido p/ raiz de menor indice");
}

int main() {
    test_dial();
    test_neighbors();
    test_edt_single_seed();
    test_watershed_ridge();
    if (failures) { std::printf("\n%d verificacao(oes) FALHARAM\n", failures); return 1; }
    std::printf("\nTODOS os testes de nucleo passaram.\n");
    return 0;
}
