# Image Foresting Transform Particionada com MPI

Projeto final de *Programação e Arquitetura de Computadores Paralelos*.
Ana Paula Pereira Theobald, Rafael Araujo Magesty.

Implementa a **Image Foresting Transform (IFT)** sequencial (baseline com fila de
Dial) e uma versão em **memória distribuída com MPI** no estilo *Partitioned IFT*
(PIFT): cada processo calcula a IFT do seu bloco e as fronteiras são corrigidas por
rodadas de IFT diferencial (DIFT). Dois operadores são avaliados: **watershed** por
marcadores (`fmax` sobre o gradiente) e **transformada de distância euclidiana**
(`feuc`), em grades 2D e 3D.

## Estrutura

```
src/
  grid.hpp        Grade N-D (2D/3D), indexação e adjacência de faces (4/6-viz.)
  dial_queue.hpp  Fila de prioridade por baldes (fila de Dial)
  operators.hpp   Funções de custo: fmax (watershed) e feuc (EDT)
  ift.hpp         IFT/DIFT: primitiva de relaxação + laço de propagação
  partition.hpp   Decomposição de blocos + empacotar/relaxar planos de fronteira
  synth.hpp       Gerador determinístico de imagem e sementes
  io.hpp          Leitura/escrita PGM (2D) e RAW (3D)
  common.hpp      Checksum do mapa de custos, concordância de rótulos, CostModel
  ift_seq.cpp     Executável SEQUENCIAL (baseline)
  ift_mpi.cpp     Driver MPI (PIFT + DIFT, topologia cartesiana)
tests/
  test_core.cpp       Testes unitários (fila, vizinhança, IFT pequena)
  test_partition.cpp  PIFT SIMULADA (sem MPI) vs sequencial: mapa deve ser idêntico
  stub/mpi.h          Stub de 1 processo p/ compilar o driver MPI sem OpenMPI
scripts/
  correctness.sh  Verifica MPI == sequencial para vários P e os dois operadores
  bench.sh        Escalabilidade forte e fraca (tempo, speedup, eficiência)
  study.sh        Pontos de estudo: rodadas, fração reprocessada, comunicação
Makefile
```

## Como compilar

Pré-requisitos: `g++` (C++17) e, para a versão paralela, **OpenMPI** (`mpic++`,
`mpirun`). Na máquina do DCC: `gcc 9.4.0` + `OpenMPI 5.0.11`.

```bash
make            # compila seq + testes e, se houver mpic++, o executável MPI
make check      # compila e roda os testes (núcleo + particionamento simulado)
make mpi        # só o executável MPI (requer OpenMPI)
```

Se o OpenMPI não estiver instalado:

```bash
sudo apt install openmpi-bin libopenmpi-dev   # Ubuntu
make mpi
```

Sem OpenMPI você ainda pode validar toda a lógica:

```bash
make check      # roda o teste que simula as partições e compara com o baseline
make mpi-stub   # compila o driver MPI contra um stub de 1 processo (smoke test)
./bin/ift_mpi_stub watershed 128 128 1 8 42 --verify
```

## Como executar

### Baseline sequencial

```bash
# ift_seq <watershed|edt> <nx> <ny> [nz] [nseeds] [rngseed] [--dump prefixo]
./bin/ift_seq watershed 512 512 1 8 42
./bin/ift_seq edt 128 128 128 16 7
./bin/ift_seq watershed 512 512 1 8 42 --dump out/ws   # salva mapa de custo (PGM/RAW)
```

### Versão MPI (um processo por núcleo físico)

```bash
# mpirun -np <P> ./bin/ift_mpi <watershed|edt> <nx> <ny> [nz] [nseeds] [rngseed] [--verify]
mpirun --bind-to core -np 4 ./bin/ift_mpi watershed 512 512 1 8 42
mpirun --bind-to core -np 4 ./bin/ift_mpi edt 128 128 128 16 7 --verify
```

`--verify` faz cada processo comparar o seu bloco com a IFT sequencial global e confirma que o **mapa de custos é idêntico**
ao da IFT sequencial (critério de corretude da proposta). O programa também imprime
tempo, número de rodadas de fronteira, voxels reprocessados pela DIFT, volume de
comunicação e memória por processo.

### Experimentos

```bash
# Corretude para vários P e os dois operadores
scripts/correctness.sh

# Escalabilidade forte (problema fixo) e fraca (cresce com P)
PROCS="1 2 4" scripts/bench.sh forte watershed 1024 1024 1 8
PROCS="1 2 4" scripts/bench.sh fraca edt 64 128 128 16

# Pontos de estudo em função de P (rodadas, reprocessamento, comunicação)
PROCS="1 2 4" scripts/study.sh watershed 512 512 1 4   # poucas sementes
PROCS="1 2 4" scripts/study.sh edt 128 128 128 32
```

## Notas de projeto e corretude

- **Mesmo mapa de custos, rótulos podem diferir.** O mapa de custos `C` é único e a
  versão paralela reproduz exatamente o do baseline (verificado voxel a voxel). Já os
  rótulos podem divergir onde há **empates de custo** (comuns no `fmax`), que geram
  florestas diferentes mas igualmente ótimas; por isso medimos a *concordância* de
  rótulos em vez de exigir igualdade.

- **Propagação *label-correcting*.** A IFT usa a fila de Dial com remoção preguiçosa.
  O resultado independe da ordem de processamento, o que garante que sequencial e
  particionada convergem para o mesmo ponto-fixo — inclusive para a EDT por
  distância² na adjacência de faces, que não é "suave". (A EDT aqui é a IFT-EDT,
  aproximada para essa adjacência; a corretude é definida como igualdade ao baseline,
  conforme a proposta.)

- **Distribuição dos dados.** A imagem sintética é uma função fechada das coordenadas
  globais, então cada processo gera **só o seu bloco** e nunca aloca nada do tamanho da
  imagem global: a memória por processo cai com 1/P. Num pipeline real isso seria
  leitura paralela (ex.: cada processo lê a sua região do volume BrainWeb). A única
  exceção é `--verify`, que recalcula a IFT global em cada processo (só para testes).
  A memória reportada é a do estado **persistente** por processo.

- **Limitação declarada (proposta §4).** Em um único nó, as mensagens MPI trafegam
  por memória compartilhada, o que subestima o custo real de rede. Por isso o
  **volume de comunicação** é reportado separadamente do tempo.

- **Hipótese esperada.** No watershed com poucas sementes, os caminhos cruzam muitas
  partições: espera-se mais rodadas de fronteira e mais reprocessamento com P maior,
  limitando o speedup. A transformada de distância, com sementes bem distribuídas,
  deve escalar melhor. Use `scripts/study.sh` para observar isso.
