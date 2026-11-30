#!/usr/bin/env bash
# weak_true.sh - escalabilidade fraca "de verdade": trabalho E densidade de sementes
# constantes por processo.
#
# Por que: run_all.sh (tag weak) e weak_slab.sh mantem o NUMERO de sementes fixo
# (16 no watershed, 64 na EDT) enquanto o volume cresce P vezes, entao a densidade
# de sementes cai P vezes e a maioria dos processos fica sem semente (como no caso
# de sementes concentradas). Aqui:
#   - volume 128 x 128 x 128*P, fatias ao longo de z (1 cubo 128^3 por processo);
#   - sementes = SPP_WS*P (watershed) e SPP_EDT*P (EDT).
# Eficiencia fraca = T(1)/T(P); nao precisa da base sequencial.
# Obs.: o gerador sintetico do watershed custa O(voxels x sementes), entao o preparo
# cresce com P^2; so o tempo da IFT interessa aqui.
#
# Uso:  HOSTFILE=~/hosts scripts/weak_true.sh        (saida: results/weak_true.csv)
set -u
cd "$(dirname "$0")/.."
REPS=${REPS:-3}
WEAK=${WEAK:-128}
SPP_WS=${SPP_WS:-4}
SPP_EDT=${SPP_EDT:-16}
PROCS=${PROCS:-"1 2 4 8 16 32 64"}
OUT=${OUT:-results/weak_true.csv}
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
echo "[$(date +%H:%M:%S)] fraca com densidade de sementes constante ($SPP_WS/$SPP_EDT por processo)"
for p in $PROCS; do
  nz=$((WEAK * p))
  for args in "edt $WEAK $WEAK $nz $((SPP_EDT * p)) 7" "watershed $WEAK $WEAK $nz $((SPP_WS * p)) 42"; do
    for r in $(seq "$REPS"); do
      out=$(mpirun $SPREAD -np "$p" bin/ift_mpi $args --decomp slab --csv --tag weak-true 2>&1)
      if ! echo "$out" | grep -q '^CSV,'; then echo "FALHOU: P=$p $args :: $(echo "$out" | tail -3)"; continue; fi
      emit "$out"
    done
  done
  echo "[$(date +%H:%M:%S)] P=$p ok"
done
echo "[$(date +%H:%M:%S)] pronto: $(($(wc -l < "$OUT") - 1)) linhas em $OUT"
