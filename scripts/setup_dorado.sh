#!/usr/bin/env bash
# Dorado 0.9.6 is the last release that can basecall R9.4.1 data. About 5 GB, so it goes to scratch.
set -euo pipefail
cd "$VSC_SCRATCH"
[ -x dorado-0.9.6-linux-x64/bin/dorado ] || {
  wget -c https://cdn.oxfordnanoportal.com/software/analysis/dorado-0.9.6-linux-x64.tar.gz
  tar xzf dorado-0.9.6-linux-x64.tar.gz && rm dorado-0.9.6-linux-x64.tar.gz
}
dorado=$PWD/dorado-0.9.6-linux-x64/bin/dorado
mkdir -p dorado-models
mods=dna_r9.4.1_e8_sup@v3.3_5mCG_5hmCG@v0
for m in dna_r9.4.1_e8_sup@v3.3 dna_r9.4.1_e8_sup@v3.6 "$mods"; do
  [ -s "dorado-models/$m/config.toml" ] || "$dorado" download --model "$m" --models-directory dorado-models
  [ -s "dorado-models/$m/config.toml" ] || { echo "MISSING: $m" >&2; exit 1; }
  echo "OK $m"
done
echo "$mods" > dorado-models/mods.txt
echo "all models ready"
