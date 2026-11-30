# Rodando no CloudLab (4 nós, SSH)

## 1. Criar o experimento
- Em cloudlab.us → *Start Experiment* → perfil **`small-lan`**.
- Parâmetros: **4 nós**, imagem **Ubuntu 22.04**, tipo de nó igual para todos
  (ex.: `m510`, `c220g5` ou `xl170`, o que estiver disponível). Marque
  *physical nodes* (não VMs).
- O perfil cria uma **LAN experimental** (10.10.1.x) entre os nós; os nomes
  `node0..node3` já resolvem para ela.
- Reserve com antecedência (*Reservations*) se o prazo for apertado.

## 2. Conectar e preparar (uma vez)
Do seu computador (o `-A` repassa sua chave para o node0 alcançar os outros nós):

    ssh -A <usuario>@<host-do-node0>     # endereço na aba "List View"
    git clone <repo> comp-paralela        # ou: scp/rsync do seu WSL
    cd comp-paralela
    NODES="node0 node1 node2 node3" scripts/cloudlab/setup.sh

O `setup.sh` instala OpenMPI/compilador/matplotlib em todos os nós, cria uma
chave SSH do cluster, copia o repositório para o mesmo caminho em todos os nós,
compila em cada um, gera `~/hosts` e termina rodando `hostname` em 4 processos,
um por nó. Você deve ver os 4 nomes diferentes.

Para baixar o BrainWeb, coloque o arquivo em `data/t1_brainweb.rawb` no **node0**
e rode o `setup.sh` de novo (ele copia `data/` para os outros nós). Só o rank 0
lê o arquivo, mas manter igual em todos evita surpresas.

## 3. Corretude no cluster (antes de medir!)

    HOSTFILE=~/hosts PROCS="1 2 4 8 16" scripts/correctness.sh

Esperado: `falhas=0` (alguns `APROX` de EDT são normais, ver PROBLEMS.md).

## 4. Experimentos

    HOSTFILE=~/hosts scripts/run_all.sh            # padrão: SIZE=256, REPS=5
    python3 scripts/plot.py results/all_*.csv      # gráficos em results/plots/

Tempo aproximado: 20–40 min com os padrões. Para um ensaio rápido:
`SIZE=96 REPS=1 HOSTFILE=~/hosts scripts/run_all.sh`.

Traga os resultados para o seu computador:

    scp -r <usuario>@<host-do-node0>:comp-paralela/results .

## Problemas comuns
- **mpirun trava ou "unable to reach"**: a rede errada foi escolhida. Rode
  `scripts/cloudlab/mpinet.sh`; deve imprimir a faixa 10.10.1.0/24. Se não,
  exporte `MPI_NET=10.10.1.0/24`.
- **"Host key verification failed"**: rode o `setup.sh` de novo (ele popula o
  `known_hosts` de todos os pares de nós).
- **"not enough slots"**: confira `~/hosts`; com 16 processos em 4 nós cada nó
  precisa de `slots>=4`.
- **Binário diferente entre nós**: o `setup.sh` recompila em cada nó; se mudar o
  código, rode-o de novo.
