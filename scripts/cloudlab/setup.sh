#!/usr/bin/env bash
# setup.sh - prepara o cluster CloudLab (rodar NO node0, conectado com `ssh -A`).
#
#   1. instala OpenMPI + compilador + matplotlib em todos os nos
#   2. cria uma chave SSH do cluster e instala em todos os nos (mpirun usa ssh)
#   3. copia o repositorio para o MESMO caminho em todos os nos e compila em cada um
#   4. gera ~/hosts (hostfile do OpenMPI) com o numero de nucleos de cada no
#   5. teste: um processo por no imprime o hostname
#
# Uso (no node0, de dentro do repositorio):
#   NODES="node0 node1 node2 node3" scripts/cloudlab/setup.sh
set -euo pipefail
NODES=${NODES:-"node0 node1 node2 node3"}
REPO=$(cd "$(dirname "$0")/../.." && pwd)
SSHO="-o StrictHostKeyChecking=accept-new -o BatchMode=yes"

echo "== 1/5 pacotes"
for n in $NODES; do
  ssh $SSHO "$n" "sudo apt-get update -qq && sudo DEBIAN_FRONTEND=noninteractive apt-get install -y -qq \
      build-essential openmpi-bin libopenmpi-dev rsync python3-matplotlib >/dev/null" &
done
wait

echo "== 2/5 chave ssh do cluster"
[ -f ~/.ssh/id_cluster ] || ssh-keygen -q -t ed25519 -N "" -f ~/.ssh/id_cluster
PUB=$(cat ~/.ssh/id_cluster.pub)
for n in $NODES; do
  scp -q $SSHO ~/.ssh/id_cluster ~/.ssh/id_cluster.pub "$n":.ssh/
  ssh $SSHO "$n" "grep -qF '$PUB' ~/.ssh/authorized_keys || echo '$PUB' >> ~/.ssh/authorized_keys; \
    grep -q id_cluster ~/.ssh/config 2>/dev/null || printf 'Host *\n  IdentityFile ~/.ssh/id_cluster\n  StrictHostKeyChecking accept-new\n' >> ~/.ssh/config; \
    chmod 600 ~/.ssh/config ~/.ssh/id_cluster"
done
# todos os nos precisam se conhecer (known_hosts) - mpirun abre ssh entre eles
for a in $NODES; do for b in $NODES; do
  ssh $SSHO "$a" "ssh -o StrictHostKeyChecking=accept-new -o BatchMode=yes $b true" </dev/null
done; done

echo "== 3/5 codigo em $REPO (todos os nos) + compilacao"
for n in $NODES; do
  ssh $SSHO "$n" "mkdir -p '$REPO'"
  rsync -a --delete --exclude bin --exclude results --exclude .git "$REPO"/ "$n:$REPO/"
done
for n in $NODES; do ssh $SSHO "$n" "cd '$REPO' && make -s clean && make -s all" & done
wait

echo "== 4/5 hostfile ~/hosts"
: > ~/hosts
for n in $NODES; do
  c=$(ssh $SSHO "$n" "lscpu -p=core | grep -v '^#' | sort -u | wc -l")   # nucleos fisicos
  echo "$n slots=$c" >> ~/hosts
done
cat ~/hosts

echo "== 5/5 teste (1 processo por no)"
NET=$(scripts/cloudlab/mpinet.sh)
mpirun --hostfile ~/hosts --map-by node $NET -np $(echo $NODES | wc -w) hostname
echo "OK. Proximo passo: HOSTFILE=~/hosts scripts/correctness.sh"
