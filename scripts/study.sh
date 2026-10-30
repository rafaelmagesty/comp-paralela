#!/usr/bin/env bash
# study.sh - coleta os "pontos de estudo" da proposta em funcao do numero de
# particoes: rodadas de fronteira, fracao reprocessada pela DIFT e comunicacao.
# Compara watershed (poucas sementes -> caminhos cruzam muitas particoes) com EDT.
#
# Uso: scripts/study.sh [watershed|edt] [nx ny nz nseeds]
set -u
BIN=bin/ift_mpi
MPIRUN=${MPIRUN:-mpirun}
PROCS=${PROCS:-"1 2 4"}
op=${1:-watershed}
NX=${2:-256}; NY=${3:-256}; NZ=${4:-1}; SEEDS=${5:-4}

if [ ! -x "$BIN" ]; then echo "compile antes: make mpi"; exit 1; fi

echo "# op=$op dims=${NX}x${NY}x${NZ} seeds=$SEEDS"
echo -e "P\trodadas\treproc_frac\tcomm_KiB"
for p in $PROCS; do
  out=$("$MPIRUN" --bind-to core -np "$p" "$BIN" "$op" "$NX" "$NY" "$NZ" "$SEEDS" 7 2>/dev/null)
  rounds=$(echo "$out" | awk -F'rodadas=' '/rodadas=/{split($2,a," ");print a[1]}')
  reproc=$(echo "$out" | grep -oE '\([0-9.]+x da imagem\)' | grep -oE '[0-9.]+')
  comm=$(echo "$out"   | awk -F'comunicacao=' '/comunicacao=/{split($2,a," ");print a[1]}')
  echo -e "$p\t${rounds:-?}\t${reproc:-?}\t${comm:-?}"
done
