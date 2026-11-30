#!/usr/bin/env bash
# huge.sh - volumes que NAO cabem na memoria de um no (62 GB), so no cluster.
#   EDT 1500^3       (~3,4 bilhoes de voxels, ~94 GB de estado)
#   watershed 1400^3 (~2,7 bilhoes de voxels, ~88 GB + gradiente global no rank 0)
# P=64 (16 por no). Sem baseline sequencial (impossivel num no, e esse o ponto).
# Registra o pico de memoria usada em cada no durante cada execucao.
#
# Uso:  HOSTFILE=~/hosts scripts/huge.sh        (saida: results/huge.csv, huge_mem.txt)
set -u
cd "$(dirname "$0")/.."
OUT=${OUT:-results/huge.csv}
MEM=${MEM:-results/huge_mem.txt}
P=${P:-64}
[ -n "${HOSTFILE:-}" ] || { echo "defina HOSTFILE"; exit 1; }
NET=$(scripts/cloudlab/mpinet.sh)
NODES=$(awk 'NF{print $1}' "$HOSTFILE")
SPREAD="--hostfile $HOSTFILE --map-by node --bind-to core $NET"
: > "$MEM"
header_done=0
log() { echo "[$(date +%H:%M:%S)] $*"; }

run() {   # descricao, args...
  local desc=$1; shift
  # amostrador: memoria usada (MiB) em cada no a cada 5 s
  local tmp; tmp=$(mktemp)
  ( while true; do
      for n in $NODES; do echo "$n $(ssh -o BatchMode=yes "$n" "free -m | awk '/^Mem:/{print \$3}'")"; done
      sleep 5
    done ) > "$tmp" 2>/dev/null &
  local sp=$!
  log "inicio: $desc"
  local out; out=$(mpirun $SPREAD -np "$P" bin/ift_mpi "$@" --csv --tag huge 2>&1)
  local rc=$?
  kill $sp 2>/dev/null; wait $sp 2>/dev/null
  echo "== $desc (exit=$rc)" >> "$MEM"
  awk '{if($2>m[$1])m[$1]=$2} END{for(n in m) printf "  %s pico_usado=%.1f GB\n", n, m[n]/1024}' "$tmp" | sort >> "$MEM"
  rm -f "$tmp"
  echo "$out" | grep '^\[mpi\]' | grep -v 'rank '
  if echo "$out" | grep -q '^CSV,'; then
    if [ $header_done = 0 ]; then echo "$out" | awk '/^CSVH,/{sub(/^CSVH,/,""); print; exit}' > "$OUT"; header_done=1; fi
    echo "$out" | awk '/^CSV,/{sub(/^CSV,/,""); print}' >> "$OUT"
  else
    log "FALHOU: $desc"; echo "$out" | tail -8
  fi
}

run "edt 1500^3" edt 1500 1500 1500 64 7
run "watershed 1400^3" watershed 1400 1400 1400 16 42
log "pronto"; cat "$MEM"
