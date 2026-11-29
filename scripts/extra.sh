#!/usr/bin/env bash
# extra.sh - experimentos complementares (rodar DEPOIS de run_all.sh, nunca junto).
#
#   nseeds     watershed 256^3: numero de sementes (16/64/256/1024) em P=16 e P=64
#              -> testa diretamente "a distribuicao das sementes limita a escala"
#   placement  P=8 e P=16 empacotados num no (compara com 'strong' espalhado)
#              -> a contencao de memoria cresce com P?
#   big        escalabilidade forte em 512^3 (8x o volume padrao), P=8..64
#              -> a eficiencia em P=32/64 volta com mais trabalho por processo?
#
# Uso:  HOSTFILE=~/hosts scripts/extra.sh          (saida: results/extra.csv)
set -u
cd "$(dirname "$0")/.."
REPS=${REPS:-5}
BIGREPS=${BIGREPS:-3}
OUT=${OUT:-results/extra.csv}
mkdir -p "$(dirname "$OUT")"
[ -n "${HOSTFILE:-}" ] || { echo "defina HOSTFILE"; exit 1; }
[ -x bin/ift_mpi ] && [ -x bin/ift_seq ] || { echo "compile antes: make"; exit 1; }

NET=$(scripts/cloudlab/mpinet.sh)
FIRST=$(awk 'NF{print $1; exit}' "$HOSTFILE")
SPREAD="--hostfile $HOSTFILE --map-by node --bind-to core $NET"
PACKED="--host $FIRST:64 --map-by core --bind-to core $NET"

header_done=0
emit() {
  local out="$1"
  if [ $header_done = 0 ]; then
    echo "$out" | awk '/^CSVH,/{sub(/^CSVH,/,""); print; exit}' > "$OUT"; header_done=1
  fi
  echo "$out" | awk '/^CSV,/{sub(/^CSV,/,""); print}' >> "$OUT"
}
seq_run() {   # reps, tag, args...
  local n=$1 tag=$2; shift 2
  for r in $(seq "$n"); do emit "$(bin/ift_seq "$@" --csv --tag "$tag")"; done
}
mpi_run() {   # reps, tag, map, P, args...
  local n=$1 tag=$2 map=$3 p=$4; shift 4
  local opts=$SPREAD; [ "$map" = packed ] && opts=$PACKED
  for r in $(seq "$n"); do
    local out; out=$(mpirun $opts -np "$p" bin/ift_mpi "$@" --csv --tag "$tag" 2>&1)
    if ! echo "$out" | grep -q '^CSV,'; then echo "FALHOU: P=$p $* :: $(echo "$out" | tail -3)"; continue; fi
    emit "$out"
  done
}
log() { echo "[$(date +%H:%M:%S)] $*"; }

log "1/3 numero de sementes (watershed 256^3)"
for s in 16 64 256 1024; do
  seq_run "$REPS" nseeds-seq watershed 256 256 256 "$s" 42
  for p in 16 64; do mpi_run "$REPS" nseeds spread "$p" watershed 256 256 256 "$s" 42; done
done

log "2/3 empacotado num no, P=8 e 16"
for p in 8 16; do
  mpi_run "$REPS" placement packed "$p" watershed 256 256 256 16 42
  mpi_run "$REPS" placement packed "$p" edt 256 256 256 64 7
done

log "3/3 escalabilidade forte 512^3"
seq_run "$BIGREPS" big-seq watershed 512 512 512 16 42
seq_run "$BIGREPS" big-seq edt 512 512 512 64 7
for p in 8 16 32 64; do
  mpi_run "$BIGREPS" big spread "$p" watershed 512 512 512 16 42
  mpi_run "$BIGREPS" big spread "$p" edt 512 512 512 64 7
done

log "pronto: $(($(wc -l < "$OUT") - 1)) linhas em $OUT"
