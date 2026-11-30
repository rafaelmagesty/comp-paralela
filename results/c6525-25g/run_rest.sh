#!/usr/bin/env bash
# Resto da suite, reordenado por prioridade (maquina disponivel por pouco tempo).
# Espera o run_all.sh terminar; depois: huge, BrainWeb, fracas, nos, extra (REPS=3).
set -u
cd "$(dirname "$0")/../.."
R=results/c6525-25g
export HOSTFILE=~/hosts
while pgrep -f scripts/run_all.sh >/dev/null; do sleep 10; done
python3 scripts/plot.py $R/all_p64.csv $R/plots 2>&1 | tail -1
EDT_N=1700 WS_N=1700 OUT=$R/huge.csv MEM=$R/huge_mem.txt scripts/huge.sh 2>&1 | tee $R/huge.log
if [ -s data/t1_brainweb.rawb ]; then   # BrainWeb (secao 7 do run_all), se ja baixado
  for n in $(awk '{print $1}' ~/hosts); do rsync -a data/ $n:comp-paralela/data/; done
  PROCS="1 2 4 8 16 32 64" scripts/correctness.sh 2>&1 | tee $R/correctness_bw.log
  OUT=$R/brainweb.csv $R/brainweb.sh 2>&1 | tee $R/brainweb.log
fi
REPS=3 OUT=$R/weak_true.csv  scripts/weak_true.sh 2>&1 | tee $R/weak_true.log
REPS=3 OUT=$R/weak_slab.csv  scripts/weak_slab.sh 2>&1 | tee $R/weak_slab.log
REPS=3 OUT=$R/nodes.csv      scripts/nodes.sh     2>&1 | tee $R/nodes.log
REPS=3 BIGREPS=2 OUT=$R/extra.csv scripts/extra.sh 2>&1 | tee $R/extra.log
python3 scripts/plot_extra.py $R 2>&1 | tail -1
echo "REST DONE $(date)"
