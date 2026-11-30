#!/usr/bin/env bash
# BrainWeb apenas (secao 7/7 do run_all.sh), mesmo formato de CSV.
set -u
cd "$(dirname "$0")/../.."
REPS=${REPS:-5}; OUT=${OUT:-results/c6525-25g/brainweb.csv}; BW=data/t1_brainweb.rawb
NET=$(scripts/cloudlab/mpinet.sh); SPREAD="--hostfile $HOSTFILE --map-by node --bind-to core $NET"
header_done=0
emit() { if [ $header_done = 0 ]; then echo "$1" | awk '/^CSVH,/{sub(/^CSVH,/,""); print; exit}' > "$OUT"; header_done=1; fi
         echo "$1" | awk '/^CSV,/{sub(/^CSV,/,""); print}' >> "$OUT"; }
BWW="watershed 181 217 181 512 --input $BW"; BWE="edt 181 217 181 --input $BW"
for a in "$BWW" "$BWE"; do for r in $(seq $REPS); do emit "$(bin/ift_seq $a --csv --tag bw-seq)"; done; done
for p in 1 2 4 8 16 32 64; do for a in "$BWW" "$BWE"; do for r in $(seq $REPS); do
  out=$(mpirun $SPREAD -np $p bin/ift_mpi $a --csv --tag brainweb 2>&1)
  if echo "$out" | grep -q '^CSV,'; then emit "$out"; else echo "FALHOU: P=$p $a"; fi
done; done; done
echo "pronto: $OUT"
