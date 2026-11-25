# Image Foresting Transform Particionada com MPI

Projeto final de *Programação e Arquitetura de Computadores Paralelos*.
Ana Paula Pereira Theobald, Rafael Araujo Magesty.

Implementa a **Image Foresting Transform (IFT)** sequencial (baseline com fila de
Dial) e uma versão em **memória distribuída com MPI** no estilo *Partitioned IFT*
(PIFT): cada processo calcula a IFT do seu bloco e as fronteiras são corrigidas em
rodadas de IFT diferencial (DIFT). Dois operadores: **watershed** por marcadores
(`fmax` sobre o gradiente) e **transformada de distância euclidiana** (EDT), em 2D
e 3D. Roda em um nó ou em um cluster (CloudLab, 4 nós).

Veja também: [`PLAN.md`](PLAN.md) (plano e progresso) e
[`PROBLEMS.md`](PROBLEMS.md) (problemas encontrados e como foram resolvidos).

## Estrutura

```
src/
  grid.hpp        grade 2D/3D, indexação, vizinhança de faces (4/6-viz.)
  dial_queue.hpp  fila de prioridade por baldes (fila de Dial)
  operators.hpp   funções de custo: fmax (watershed) e feuc (EDT)
  ift.hpp         IFT/DIFT: relaxação (tryRelax) + laço de propagação
  partition.hpp   geometria dos blocos, empacotar/relaxar faces de fronteira
  problem.hpp     opções de linha de comando + construção da entrada
  synth.hpp       entradas sintéticas (células de Voronoi, sementes)
  brainweb.hpp    entrada real: volume RAW (BrainWeb), gradiente, marcadores
  common.hpp      checksum, concordância de rótulos, EDT exata (referência)
  io.hpp          imagens de saída (PGM/PPM)
  ift_seq.cpp     executável SEQUENCIAL (baseline)
  ift_mpi.cpp     executável MPI (PIFT + DIFT, topologia cartesiana)
tests/            testes de núcleo + PIFT simulada sem MPI + stub de MPI
scripts/
  correctness.sh  MPI vs sequencial em muitas configurações
  run_all.sh      todos os experimentos -> um CSV
  plot.py         gráficos + tabela-resumo a partir do CSV
  cloudlab/       setup do cluster (ver scripts/cloudlab/README.md)
```

## Compilar

Requer `g++` (C++17) e OpenMPI (`sudo apt install build-essential openmpi-bin libopenmpi-dev`).

```bash
make            # bin/ift_seq, bin/ift_mpi e testes
make check      # testes (núcleo + particionamento simulado)
```

## Entrada

Duas opções:

1. **Sintética** (padrão): só dimensões e número de sementes.
   - *watershed*: uma imagem de gradiente em **células** (padrão de Voronoi), com
     gradiente baixo dentro de cada célula e alto nas fronteiras, e uma semente no
     centro de cada célula. A segmentação correta são as próprias células.
   - *edt*: pontos-semente aleatórios; a saída é a distância² de cada voxel ao
     ponto mais próximo.
   - `--seeds cluster` põe todas as sementes num canto (estudo de balanceamento).
2. **Volume real** com `--input arquivo.raw` (BrainWeb, ver abaixo). As dimensões
   passadas na linha de comando têm de bater com o arquivo.
   - *watershed*: gradiente morfológico da RM + marcadores numa grade regular.
   - *edt*: a cabeça é separada do fundo (limiar baixo + preenchimento a partir da
     borda de cada fatia, já que osso e líquor são tão escuros quanto o fundo); a
     saída é a distância de cada voxel até a superfície da cabeça.

### Baixar o BrainWeb
https://brainweb.bic.mni.mcgill.ca/brainweb/ → *Simulated Brain Database* →
*normal brain*: modality **T1**, slice thickness **1mm**, noise **3%**, INU **20%**
→ file format **raw byte**, compression **none**. Você recebe 181×217×181 bytes
(7.109.137 bytes). Salve como `data/t1_brainweb.rawb`. Se o site entregar
`.rawb.gz`, descompacte: `gzip -dc arquivo.rawb.gz > data/t1_brainweb.rawb`.

## Saída

1. **Texto** com tempos e métricas:
   ```
   [mpi] tempo=332.5 ms  (local=316.5 troca=27.1 dift=7.2 allreduce=10.4)
   [mpi] rodadas=6  reprocessados=55460 (0.01x da imagem)  desbalanceamento=1.01
   [mpi] comunicacao=... KiB em ... mensagens  memoria_max/proc=... MiB
   ```
2. **CSV** (`--csv`): uma linha por execução, usada pelos scripts.
3. **Imagens** (`--dump out/prefixo`), da imagem 2D inteira ou da **fatia central**
   de um volume 3D:
   - `prefixo_input.pgm`: gradiente de entrada (watershed);
   - `prefixo_cost.pgm`: mapa de custos (escuro = custo baixo);
   - `prefixo_seeds.ppm`: a entrada com as sementes marcadas, na mesma cor da
     região que cada uma gerou em `_labels` (na EDT, fundo preto);
   - `prefixo_labels.ppm`: rótulos coloridos = a **segmentação** (watershed) ou as
     células de Voronoi das sementes (EDT).

   Para ver: `python3 scripts/to_png.py` converte tudo em `out/` para `.png`
   (só biblioteca padrão). Depois clique no `.png` no VS Code, ou abra a pasta no
   Windows com `explorer.exe out`.

## Executar

```bash
# sequencial
./bin/ift_seq watershed 512 512 1 16 42 --dump out/ws_seq
./bin/ift_seq edt 128 128 128 32 7

# MPI (local)
mpirun -np 4 ./bin/ift_mpi watershed 512 512 1 16 42 --verify --dump out/ws_mpi
mpirun -np 8 ./bin/ift_mpi edt 128 128 128 32 7 --decomp slab --verify

# volume real
mpirun -np 4 ./bin/ift_mpi watershed 181 217 181 512 --input data/t1_brainweb.rawb --verify
```

Opções: `--decomp block|slab`, `--seeds uniform|cluster`, `--input f.raw`,
`--bytes 1|2`, `--verify`, `--csv`, `--hosts` (mostra em que nó está cada
processo), `--dump prefixo`, `--tag texto`. No WSL/laptop, para mais processos
que núcleos, use `mpirun --oversubscribe`.

## Como saber se está certo

1. **`make check`**: compara a versão particionada (simulada, sem MPI) com a
   sequencial em vários casos, e a EDT exata com força bruta.
2. **`--verify`**: o rank 0 reúne o resultado de todos os processos, roda a IFT
   sequencial e compara:
   - **watershed**: o mapa de custos tem de ser **IDÊNTICO** (mesmo checksum).
     O custo ótimo do `fmax` é único, independente da ordem de processamento;
   - **EDT**: a IFT-EDT com vizinhança de faces é *aproximada* e depende da ordem
     de processamento, então seq e MPI podem diferir em poucos voxels. Os dois
     são comparados com a **EDT exata** (Felzenszwalb–Huttenlocher); aceita-se a
     versão paralela se ela for tão precisa quanto a sequencial em relação à EDT
     exata (no máximo 0,1% dos voxels a mais errados e erro máximo até 0,5 voxel
     maior): `EDT APROXIMADA (tao precisa quanto a seq. vs EDT exata)`;
   - **rótulos**: reporta a *concordância*. Empates de custo (nas linhas de
     divisor de águas) admitem florestas diferentes igualmente ótimas.
3. **`scripts/correctness.sh`**: roda (2) para 2D/3D, blocos/fatias,
   sementes uniformes/concentradas e P = 1, 2, 3, 4, 8, 16. Esperado: `falhas=0`.
4. **Visual**: gere `--dump` no seq e no MPI e compare as imagens de rótulos. Devem
   ser iguais, exceto por pixels nas fronteiras entre regiões.
5. **Linearidade do baseline**: `ift_seq` imprime `expansoes=`; no watershed deve
   ser igual ao número de voxels (cada voxel expandido uma vez).

## Experimentos

```bash
scripts/correctness.sh                               # local
SIZE=96 PROCS="1 2 4 8" REPS=3 scripts/run_all.sh    # ensaio local rápido
HOSTFILE=~/hosts scripts/run_all.sh                  # cluster (ver scripts/cloudlab/README.md)
python3 scripts/plot.py results/all_*.csv            # gráficos em results/plots/
```

`run_all.sh` cobre escalabilidade forte e fraca, blocos vs. fatias, sementes
uniformes vs. concentradas, processos no mesmo nó vs. espalhados (cluster) e
BrainWeb (se o arquivo existir). Cada configuração é repetida `REPS` vezes; os
gráficos usam a mediana.

## Notas de projeto

- **Distribuição dos dados**: só o rank 0 constrói/lê a entrada; cada processo
  recebe apenas o seu bloco (`MPI_Type_create_subarray`). As sementes vão por
  `MPI_Bcast`. O tempo medido exclui essa preparação (reportada à parte).
- **Fronteira**: uma mensagem por face e por rodada, com um registro
  (custo, raiz, rótulo) por voxel (`MPI_Type_create_struct`), via
  `MPI_Isend/MPI_Irecv`; término por `MPI_Allreduce(MPI_LOR)`.
- **Memória reportada**: estado persistente por processo (mapas + gradiente do
  bloco). O rank 0 também guarda a entrada global durante a preparação.
