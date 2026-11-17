#!/bin/bash
# Write an .ldcts file for ldsc.py --h2-cts: one row per group, each tested
# together with the background annotation ("<group>\t<dir>/<group>_,<dir>/<background>_").
# Groups are every *_1.l2.ldscore.gz prefix in <annot dir> except the background.
#
#   bash make_ldcts.sh annots/ markers > bins.ldcts
set -euo pipefail
DIR=${1:?usage: make_ldcts.sh <annot dir> <background name>}
BG=${2:?usage: make_ldcts.sh <annot dir> <background name>}
DIR=${DIR%/}
[ -s "$DIR/${BG}_1.l2.ldscore.gz" ] || { echo "no background LD scores: $DIR/${BG}_1.l2.ldscore.gz" >&2; exit 1; }
n=0
for f in "$DIR"/*_1.l2.ldscore.gz; do
  g=$(basename "$f" _1.l2.ldscore.gz)
  [ "$g" = "$BG" ] && continue
  printf "%s\t%s,%s\n" "$g" "$DIR/${g}_" "$DIR/${BG}_"
  n=$((n + 1))
done
[ "$n" -gt 0 ] || { echo "no group annotations in $DIR" >&2; exit 1; }
