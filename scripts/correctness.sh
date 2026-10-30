#!/usr/bin/env bash
# correctness.sh - verifica que a IFT particionada (MPI) produz o MESMO mapa de
# custos que a IFT sequencial, para varios numeros de processos e os dois operadores.
#
# Uso: scripts/correctness.sh
# Requer: make mpi (executavel bin/ift_mpi) e mpirun.
set -u
BIN=bin/ift_mpi
MPIRUN=${MPIRUN:-mpirun}
PROCS=${PROCS:-"1 2 4"}

if [ ! -x "$BIN" ]; then echo "compile antes: make mpi"; exit 1; fi

fail=0
for op in watershed edt; do
  for p in $PROCS; do
    if [ "$op" = "edt" ]; then args="edt 48 48 48 16 3"; else args="watershed 256 256 1 8 42"; fi
    out=$("$MPIRUN" --bind-to core -np "$p" "$BIN" $args --verify 2>/dev/null)
    line=$(echo "$out" | grep VERIFICACAO)
    if echo "$line" | grep -q IDENTICO; then
      echo "OK   op=$op P=$p"
    else
      echo "FALHA op=$op P=$p :: $line"; fail=1
    fi
  done
done
[ "$fail" = 0 ] && echo "TODOS corretos." || echo "HOUVE FALHAS."
exit $fail
