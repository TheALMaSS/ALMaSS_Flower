#!/bin/bash
# Run workspace of the preprint ($WS of env.sh). Run once on the login node, before or after the ALMaSS build
# (build_almass.sbatch writes $WS/build_flower); safe to rerun.
#
#   $WS/inputs/DK              -> $ALMASS_INPUTS/DK (ALMaSS working directory: crop plans, rotations, growth and crop
#                                 flower curves)
#   $WS/inputs/*.prb           -> the probe files of $ALMASS_INPUTS
#   $WS/LS/                    links to the landscape, weather and habitat flower table of every landscape of
#                              lists/landscapes.txt, and to the S2 table ($WS/scenarios/flower_resource_S2_DK_ID300.csv,
#                              analysis/s2_table.sbatch)
#   $WS/template.cfg, $WS/ovr/, $WS/lists/   copies of runs/ (the run lists name files relative to $WS)
set -euo pipefail
HERE="$(cd "$(dirname "${BASH_SOURCE[0]}")" && pwd)"
source "$HERE/../env.sh"
mkdir -p "$WS"/{inputs,LS,lists,logs,runs,scenarios}
ln -sfn "$ALMASS_INPUTS/DK" "$WS/inputs/DK"
for f in "$ALMASS_INPUTS"/*.prb; do ln -sfn "$f" "$WS/inputs/"; done
cp "$HERE/template.cfg" "$WS/template.cfg"
rm -rf "$WS/ovr"; cp -r "$HERE/ovr" "$WS/ovr"
cp "$HERE"/lists/*.txt "$WS/lists/"
for id in $(cat "$WS/lists/landscapes.txt"); do
  for s in .lsb.gz _farmref.txt .lse .lss .lsa _polyref.txt; do ln -sfn "$LANDSCAPE_DIR/$id$s" "$WS/LS/$id$s"; done
  ln -sfn "$ERA5_PRE_DIR/${id}_era5.pre" "$WS/LS/${id}_era5.pre"
  ln -sfn "$FLOWER_TABLES_DIR/flower_resource_$id.csv" "$WS/LS/flower_resource_$id.csv"
done
ln -sfn "$WS/scenarios/flower_resource_S2_DK_ID300.csv" "$WS/LS/flower_resource_S2_DK_ID300.csv"
# every DK/ file named in the template must exist
grep -o '"DK/[^"]*"' "$WS/template.cfg" | tr -d '"' | sort -u | while read -r f; do
  [ -e "$WS/inputs/$f" ] || echo "MISSING inputs/$f"; done
echo "landscapes $(wc -l < "$WS/lists/landscapes.txt"), links $(ls "$WS/LS" | wc -l)," \
     "broken $(find "$WS/LS" -xtype l | wc -l) (the S2 link stays broken until s2_table.sbatch has run)"
