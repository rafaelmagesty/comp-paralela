#!/usr/bin/env bash
# nodes.sh - mesmo P, numero de nos diferente (1 vs 2 vs 4).
# Os casos 1 no (extra.sh, tag placement) e 4 nos (run_all.sh, tag strong) ja
# existem; aqui roda o caso de 2 nos (os 2 primeiros do HOSTFILE), P = 4, 8, 16, 32.
#
# Uso:  HOSTFILE=~/hosts scripts/nodes.sh           (saida: results/nodes.csv)
set -u
cd "$(dirname "$0")/.."
REPS=${REPS:-5}
OUT=${OUT:-results/nodes.csv}
[ -n "${HOSTFILE:-}" ] || { echo "defina HOSTFILE"; exit 1; }
NET=$(scripts/cloudlab/mpinet.sh)
TWO=$(awk 'NF{print $1}' "$HOSTFILE" | head -2 | sed 's/$/:16/' | paste -sd, -)
OPTS="--host $TWO --map-by node --bind-to core $NET"
header_done=0
emit() {
  local out="$1"
  if [ $header_done = 0 ]; then
    echo "$out" | awk '/^CSVH,/{sub(/^CSVH,/,""); print; exit}' > "$OUT"; header_done=1
  fi
  echo "$out" | awk '/^CSV,/{sub(/^CSV,/,""); print}' >> "$OUT"
}
echo "[$(date +%H:%M:%S)] 2 nos: $TWO"
for p in 4 8 16 32; do
  for args in "watershed 256 256 256 16 42" "edt 256 256 256 64 7"; do
    for r in $(seq "$REPS"); do
      out=$(mpirun $OPTS -np "$p" bin/ift_mpi $args --csv --tag nodes2 2>&1)
      if ! echo "$out" | grep -q '^CSV,'; then echo "FALHOU: P=$p $args :: $(echo "$out" | tail -3)"; continue; fi
      emit "$out"
    done
  done
done
echo "[$(date +%H:%M:%S)] pronto: $(($(wc -l < "$OUT") - 1)) linhas em $OUT"
