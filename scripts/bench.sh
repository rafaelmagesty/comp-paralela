#!/usr/bin/env bash
# bench.sh - experimentos de escalabilidade da IFT particionada.
#
# Escalabilidade FORTE: problema fixo, numero de processos crescente -> speedup.
# Escalabilidade FRACA:  trabalho por processo fixo, problema cresce com P.
#
# Uso:
#   scripts/bench.sh forte <watershed|edt> <nx> <ny> <nz> <nseeds>
#   scripts/bench.sh fraca <watershed|edt> <nx_base> <ny> <nz> <nseeds>
#
# Requer o executavel MPI compilado (make mpi) e mpirun no PATH.
# Na maquina do DCC (4 nucleos fisicos), um processo por nucleo: --bind-to core.
set -u
BIN=bin/ift_mpi
MPIRUN=${MPIRUN:-mpirun}
PROCS=${PROCS:-"1 2 4"}                 # exporte PROCS="1 2 4 8" se quiser
BIND=${BIND:-"--bind-to core"}

if [ ! -x "$BIN" ]; then echo "compile antes: make mpi"; exit 1; fi

run_time() {  # ecoa o tempo em ms da saida do ift_mpi
  "$MPIRUN" $BIND -np "$1" "$BIN" "${@:2}" 2>/dev/null \
    | awk -F'tempo=' '/tempo=/{split($2,a," ");print a[1]}'
}

mode=${1:?forte|fraca}; op=${2:?}; NX=${3:?}; NY=${4:?}; NZ=${5:?}; SEEDS=${6:?}

echo "# modo=$mode op=$op base=${NX}x${NY}x${NZ} seeds=$SEEDS"
echo -e "P\tdims\ttempo_ms\tspeedup\teficiencia"

base=""
for p in $PROCS; do
  if [ "$mode" = "forte" ]; then
    dims="$NX $NY $NZ"; label="${NX}x${NY}x${NZ}"
  else
    # escalabilidade fraca: cresce o eixo X proporcional a P (carga/proc ~ constante)
    nx=$(( NX * p )); dims="$nx $NY $NZ"; label="${nx}x${NY}x${NZ}"
  fi
  t=$(run_time "$p" "$op" $dims "$SEEDS" 7)
  [ -z "$t" ] && { echo -e "$p\t$label\tFALHOU"; continue; }
  if [ -z "$base" ]; then base=$t; fi
  su=$(awk -v b="$base" -v t="$t" 'BEGIN{printf "%.2f", (t>0)?b/t:0}')
  ef=$(awk -v s="$su" -v p="$p" 'BEGIN{printf "%.2f", s/p}')
  echo -e "$p\t$label\t$t\t$su\t$ef"
done
