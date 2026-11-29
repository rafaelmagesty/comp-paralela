#!/usr/bin/env bash
# correctness.sh - a IFT particionada (MPI) resolve o mesmo problema que a IFT
# sequencial? Varre operador x decomposicao x sementes x P.
#   watershed: o mapa de custos tem que ser IDENTICO;
#   edt: identico ou "approx" (IFT-EDT depende da ordem; < 0.1% dos voxels).
#
# Uso:
#   scripts/correctness.sh                         # local (WSL), --oversubscribe
#   HOSTFILE=~/hosts scripts/correctness.sh        # cluster
#   PROCS="1 2 4" scripts/correctness.sh
set -u
cd "$(dirname "$0")/.."
BIN=bin/ift_mpi
PROCS=${PROCS:-"1 2 3 4 8 16"}
if [ -n "${HOSTFILE:-}" ]; then
  # Restringe o MPI a LAN experimental: com todas as interfaces (rede de controle
  # + LAN), mensagens grandes entre nos chegam corrompidas ou travam.
  MPIOPTS=${MPIOPTS:-"--hostfile $HOSTFILE --map-by node $(scripts/cloudlab/mpinet.sh)"}
else
  MPIOPTS=${MPIOPTS:-"--oversubscribe"}
fi
[ -x "$BIN" ] || { echo "compile antes: make mpi"; exit 1; }

CASES=(
  "watershed 256 200 1 8 42"
  "watershed 40 48 36 6 5"
  "edt 64 64 1 8 1"
  "edt 48 40 36 16 3"
)
[ -f data/t1_brainweb.rawb ] && CASES+=(
  "watershed 181 217 181 512 --input data/t1_brainweb.rawb"
  "edt 181 217 181 --input data/t1_brainweb.rawb"
)

ok=0; approx=0; fail=0
for c in "${CASES[@]}"; do
  for dec in block slab; do
    for sm in uniform cluster; do
      for p in $PROCS; do
        out=$(mpirun $MPIOPTS -np "$p" "$BIN" $c --decomp $dec --seeds $sm --verify --csv 2>&1)
        # coluna 'verify' localizada pelo nome no cabecalho (CSVH e CSV tem os mesmos campos)
        st=$(echo "$out" | awk -F, '/^CSVH,/{for(i=1;i<=NF;i++) if($i=="verify") c=i} /^CSV,/{print $c}')
        case "$st" in
          ok)     ok=$((ok+1)) ;;
          approx) approx=$((approx+1)); echo "APROX P=$p $dec $sm :: $c :: $(echo "$out" | grep 'EDT vs exata')" ;;
          *)      fail=$((fail+1)); echo "FALHA P=$p $dec $sm :: $c"; echo "$out" | grep -v '^CSV' | tail -4 ;;
        esac
      done
    done
  done
done
echo "identicos=$ok  edt_aproximados=$approx  falhas=$fail"
[ "$fail" = 0 ]
