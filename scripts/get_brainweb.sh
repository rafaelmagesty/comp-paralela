#!/usr/bin/env bash
# get_brainweb.sh - baixa o volume BrainWeb usado nos experimentos
# (T1, normal, 1 mm, ruido 3%, INU 20%, raw byte) em data/t1_brainweb.rawb.
# O formulario do BrainWeb pede nome, instituicao e e-mail:
#   BW_NAME="Seu Nome" BW_EMAIL=voce@exemplo.com scripts/get_brainweb.sh
set -euo pipefail
cd "$(dirname "$0")/.."
: "${BW_EMAIL:?defina BW_EMAIL}"
BW_NAME=${BW_NAME:-Ana Paula Pereira Theobald}
BW_INST=${BW_INST:-UFMG}
mkdir -p data
curl -sf -X POST https://brainweb.bic.mni.mcgill.ca/cgi/brainweb1 \
  --data-urlencode 'do_download_alias=T1 ICBM normal 1mm pn3 rf20' \
  --data-urlencode 'format_value=raw_byte' \
  --data-urlencode 'zip_value=gnuzip' \
  --data-urlencode "who_name=$BW_NAME" \
  --data-urlencode "who_institution=$BW_INST" \
  --data-urlencode "who_email=$BW_EMAIL" \
  --data-urlencode 'download_for_real=[Start download!]' \
  -o data/t1.rawb.gz
gzip -dc data/t1.rawb.gz > data/t1_brainweb.rawb
sz=$(stat -c %s data/t1_brainweb.rawb)
if [ "$sz" != 7109137 ]; then echo "tamanho inesperado: $sz bytes (esperado 7109137)"; exit 1; fi
rm -f data/t1.rawb.gz
echo "ok: data/t1_brainweb.rawb ($sz bytes)"
