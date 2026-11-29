#!/usr/bin/env bash
# placement_socket.sh - um no, processos ALTERNANDO os 2 sockets (--map-by socket).
#
# Por que: o teste 'placement' usa --map-by core, que poe ate 8 processos todos no
# socket 0 (cores 0-7) e deixa o segundo socket (e seu controlador de memoria)
# ocioso. Este teste separa os dois efeitos:
#   1 socket (placement, P<=8)  vs  1 no / 2 sockets (este)  vs  4 nos (strong)
#
# Uso:  HOSTFILE=~/hosts scripts/placement_socket.sh   (saida: results/placement_socket.csv)
set -u
cd "$(dirname "$0")/.."
REPS=${REPS:-5}
OUT=${OUT:-results/placement_socket.csv}
[ -n "${HOSTFILE:-}" ] || { echo "defina HOSTFILE"; exit 1; }
NET=$(scripts/cloudlab/mpinet.sh)
FIRST=$(awk 'NF{print $1; exit}' "$HOSTFILE")
OPTS="--host $FIRST:64 --map-by socket --bind-to core $NET"
header_done=0
emit() {
  local out="$1"
  if [ $header_done = 0 ]; then
    echo "$out" | awk '/^CSVH,/{sub(/^CSVH,/,""); print; exit}' > "$OUT"; header_done=1
  fi
  echo "$out" | awk '/^CSV,/{sub(/^CSV,/,""); print}' >> "$OUT"
}
echo "[$(date +%H:%M:%S)] 1 no, alternando sockets"
for p in 2 4 8; do
  for args in "watershed 256 256 256 16 42" "edt 256 256 256 64 7"; do
    for r in $(seq "$REPS"); do
      out=$(mpirun $OPTS -np "$p" bin/ift_mpi $args --csv --tag placement-socket 2>&1)
      if ! echo "$out" | grep -q '^CSV,'; then echo "FALHOU: P=$p $args :: $(echo "$out" | tail -3)"; continue; fi
      emit "$out"
    done
  done
done
echo "[$(date +%H:%M:%S)] pronto: $(($(wc -l < "$OUT") - 1)) linhas em $OUT"
