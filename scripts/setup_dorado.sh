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
"$dorado" download --list 2>&1 | grep -o 'dna_r9.4.1[^ ]*' | sort -u | tee dorado-models/available.txt
mods=$(grep 'sup@v3.3_5mCG_5hmCG' dorado-models/available.txt | tail -1)
for m in dna_r9.4.1_e8_sup@v3.3 dna_r9.4.1_e8_sup@v3.6 "$mods"; do
  "$dorado" download --model "$m" --models-directory dorado-models
done
echo "$mods" > dorado-models/mods.txt
ls dorado-models
