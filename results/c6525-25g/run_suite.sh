#!/usr/bin/env bash
# Suite completa no cluster c6525-25g (CloudLab Utah, 4 x AMD EPYC 7302P).
# Rodar de dentro do repositorio no node-0:  results/c6525-25g/run_suite.sh
set -u
cd "$(dirname "$0")/../.."
R=results/c6525-25g
export HOSTFILE=~/hosts
P64="1 2 4 8 16 32 64"
{ date; hostname; cat /var/emulab/boot/nodetype 2>/dev/null; lscpu; free -g; cat ~/hosts
  mpirun --version | head -1; g++ --version | head -1; lsb_release -d; uname -r
  git rev-parse HEAD; } > $R/machine.txt 2>&1
PROCS="$P64" scripts/correctness.sh            2>&1 | tee $R/correctness.log
PROCS="$P64" OUT=$R/all_p64.csv scripts/run_all.sh 2>&1 | tee $R/run_all_p64.log
OUT=$R/extra.csv      scripts/extra.sh          2>&1 | tee $R/extra.log
OUT=$R/nodes.csv      scripts/nodes.sh          2>&1 | tee $R/nodes.log
OUT=$R/weak_slab.csv  scripts/weak_slab.sh      2>&1 | tee $R/weak_slab.log
OUT=$R/weak_true.csv  scripts/weak_true.sh      2>&1 | tee $R/weak_true.log
EDT_N=1700 WS_N=1700 OUT=$R/huge.csv MEM=$R/huge_mem.txt scripts/huge.sh 2>&1 | tee $R/huge.log
python3 scripts/plot.py $R/all_p64.csv $R/plots 2>&1 | tail -2
python3 scripts/plot_extra.py $R 2>&1 | tail -2
echo "SUITE DONE $(date)"
