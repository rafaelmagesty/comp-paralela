#!/usr/bin/env bash
# run_all.sh - roda TODOS os experimentos da proposta e grava um unico CSV.
#
# Experimentos (coluna 'tag' do CSV):
#   seq        baseline sequencial (base do speedup)
#   strong     escalabilidade forte: problema fixo, P crescente (spread pelos nos)
#   weak       escalabilidade fraca: nz cresce com P (carga/processo ~ constante)
#   decomp     blocos 2D/3D vs fatias 1D (mesmo P)
#   seeds      sementes uniformes vs concentradas (balanceamento, rodadas)
#   placement  mesmo P empacotado num no (memoria compartilhada) vs espalhado
#   brainweb   escalabilidade forte no volume real (se data/t1_brainweb.rawb existir)
#
# Uso:
#   HOSTFILE=~/hosts scripts/run_all.sh                  # cluster (CloudLab)
#   SIZE=64 PROCS="1 2 4" REPS=1 scripts/run_all.sh      # teste rapido local
#
# Variaveis: SIZE (aresta do cubo sintetico, padrao 256), WEAK (aresta por
# processo na fraca, padrao 128), PROCS, REPS (repeticoes, padrao 5), OUT.
set -u
cd "$(dirname "$0")/.."
SIZE=${SIZE:-256}
WEAK=${WEAK:-128}
PROCS=${PROCS:-"1 2 4 8 16"}
REPS=${REPS:-5}
OUT=${OUT:-results/all_$(date +%Y%m%d_%H%M%S).csv}
BW=data/t1_brainweb.rawb
mkdir -p "$(dirname "$OUT")"
[ -x bin/ift_mpi ] && [ -x bin/ift_seq ] || { echo "compile antes: make"; exit 1; }

NET=$(scripts/cloudlab/mpinet.sh)
if [ -n "${HOSTFILE:-}" ]; then
  FIRST=$(awk 'NF{print $1; exit}' "$HOSTFILE")
  SPREAD="--hostfile $HOSTFILE --map-by node --bind-to core $NET"
  PACKED="--host $FIRST:64 --map-by core --bind-to core $NET"
else
  SPREAD="--oversubscribe"; PACKED="--oversubscribe"
fi

header_done=0
emit() {   # filtra a linha CSV da saida do programa e anexa ao arquivo
  local out="$1"
  if [ $header_done = 0 ]; then
    echo "$out" | awk '/^CSVH,/{sub(/^CSVH,/,""); print; exit}' > "$OUT"; header_done=1
  fi
  echo "$out" | awk '/^CSV,/{sub(/^CSV,/,""); print}' >> "$OUT"
}
seq_run() {   # tag, args...
  local tag=$1; shift
  for r in $(seq "$REPS"); do emit "$(bin/ift_seq "$@" --csv --tag "$tag")"; done
}
mpi_run() {   # tag, map(spread|packed), P, args...
  local tag=$1 map=$2 p=$3; shift 3
  local opts=$SPREAD; [ "$map" = packed ] && opts=$PACKED
  for r in $(seq "$REPS"); do
    local out; out=$(mpirun $opts -np "$p" bin/ift_mpi "$@" --csv --tag "$tag" 2>&1)
    if ! echo "$out" | grep -q '^CSV,'; then echo "FALHOU: P=$p $* :: $(echo "$out" | tail -3)"; continue; fi
    emit "$out"
  done
}
log() { echo "[$(date +%H:%M:%S)] $*"; }

WS="watershed $SIZE $SIZE $SIZE 16 42"
ED="edt $SIZE $SIZE $SIZE 64 7"

log "mapeamento dos processos:"; mpirun $SPREAD -np "$(echo $PROCS | awk '{print $NF}')" bin/ift_mpi $WS --hosts 2>&1 | grep 'rank\|nos='

log "1/7 baseline sequencial"
seq_run seq $WS
seq_run seq $ED
seq_run seq $WS --seeds cluster

log "2/7 escalabilidade forte"
for p in $PROCS; do mpi_run strong spread "$p" $WS; mpi_run strong spread "$p" $ED; done

log "3/7 escalabilidade fraca (nz = $WEAK * P)"
for p in $PROCS; do
  nz=$((WEAK * p))
  seq_run weak-seq watershed $WEAK $WEAK $nz 16 42
  mpi_run weak spread "$p" watershed $WEAK $WEAK $nz 16 42
  mpi_run weak spread "$p" edt $WEAK $WEAK $nz 64 7
done

log "4/7 decomposicao: blocos vs fatias"
for p in $PROCS; do [ "$p" = 1 ] && continue
  mpi_run decomp spread "$p" $WS --decomp slab
  mpi_run decomp spread "$p" $ED --decomp slab
done

log "5/7 sementes concentradas"
for p in $PROCS; do mpi_run seeds spread "$p" $WS --seeds cluster; done

log "6/7 empacotado (1 no) vs espalhado (4 nos)"
if [ -n "${HOSTFILE:-}" ]; then
  for p in 2 4; do mpi_run placement packed "$p" $WS; mpi_run placement packed "$p" $ED; done
else
  log "   (sem HOSTFILE: pulado)"
fi

log "7/7 BrainWeb"
if [ -f "$BW" ]; then
  BWW="watershed 181 217 181 512 --input $BW"
  BWE="edt 181 217 181 --input $BW"
  seq_run bw-seq $BWW; seq_run bw-seq $BWE
  for p in $PROCS; do mpi_run brainweb spread "$p" $BWW; mpi_run brainweb spread "$p" $BWE; done
else
  log "   ($BW nao encontrado: pulado - ver PLAN.md para baixar)"
fi

log "pronto: $(($(wc -l < "$OUT") - 1)) linhas em $OUT"
log "graficos: python3 scripts/plot.py $OUT"
