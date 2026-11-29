#!/usr/bin/env bash
# weak_slab.sh - escalabilidade fraca com decomposicao em FATIAS ao longo de z.
#
# Por que: na fraca o volume cresce so em z (128 x 128 x 128*P). MPI_Dims_create
# escolhe a grade de processos sem olhar a forma do volume: em P=64 ele usa 4x4x4,
# e cada processo recebe um "bastao" de 32x32x2048 (8x mais superficie de fronteira
# que um cubo). Com --decomp slab a grade e 1x1xP e cada processo recebe exatamente
# um cubo 128^3, que e o que a escalabilidade fraca pretende medir.
#
# Uso:  HOSTFILE=~/hosts scripts/weak_slab.sh        (saida: results/weak_slab.csv)
set -u
cd "$(dirname "$0")/.."
REPS=${REPS:-5}
WEAK=${WEAK:-128}
PROCS=${PROCS:-"1 2 4 8 16 32 64"}
OUT=${OUT:-results/weak_slab.csv}
[ -n "${HOSTFILE:-}" ] || { echo "defina HOSTFILE"; exit 1; }
NET=$(scripts/cloudlab/mpinet.sh)
SPREAD="--hostfile $HOSTFILE --map-by node --bind-to core $NET"
header_done=0
emit() {
  local out="$1"
  if [ $header_done = 0 ]; then
    echo "$out" | awk '/^CSVH,/{sub(/^CSVH,/,""); print; exit}' > "$OUT"; header_done=1
  fi
  echo "$out" | awk '/^CSV,/{sub(/^CSV,/,""); print}' >> "$OUT"
}
echo "[$(date +%H:%M:%S)] fraca com fatias (nz = $WEAK * P)"
for p in $PROCS; do
  nz=$((WEAK * p))
  for args in "watershed $WEAK $WEAK $nz 16 42" "edt $WEAK $WEAK $nz 64 7"; do
    for r in $(seq "$REPS"); do
      out=$(mpirun $SPREAD -np "$p" bin/ift_mpi $args --decomp slab --csv --tag weak-slab 2>&1)
      if ! echo "$out" | grep -q '^CSV,'; then echo "FALHOU: P=$p $args :: $(echo "$out" | tail -3)"; continue; fi
      emit "$out"
    done
  done
done
echo "[$(date +%H:%M:%S)] pronto: $(($(wc -l < "$OUT") - 1)) linhas em $OUT"
