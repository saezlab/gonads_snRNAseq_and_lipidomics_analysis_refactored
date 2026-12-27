#!/usr/bin/env bash
# Export one pyramid level of every CellSens .vsi slide to OME-TIFF and write
# the acquisition settings (channel names, exposures, pixel size) to a table,
# because bfconvert does not carry them into the exported level.
#
# usage: export_level.sh <vsi_dir> <work_dir> [series=13]
#   series 12 = full resolution (0.65 um/px, 10x); 13 = 2x down (1.30 um/px)
# needs: bftools (bfconvert, showinf) on PATH, or set BF to the bftools directory
set -euo pipefail
VSI=$1; WORK=$2; SER=${3:-13}
BF=${BF:-$(dirname "$(command -v bfconvert || echo /usr/bin/bfconvert)")}
OUT=$WORK/level$SER; mkdir -p "$OUT"
export BF_MAX_MEM=8g

# 1. export (parallel, skip files already exported)
ls "$VSI"/*.vsi | xargs -P 18 -I{} sh -c '
  b=$(basename "{}" .vsi); o="'"$OUT"'/$b.ome.tif"
  [ -s "$o" ] && exit 0
  "'"$BF"'/bfconvert" -no-upgrade -overwrite -series '"$SER"' -bigtiff -compression LZW "{}" "$o" > "'"$OUT"'/$b.log" 2>&1 \
    || { echo "FAIL $b" >&2; exit 1; }'

# 2. acquisition table from the full-resolution fluorescence series (OME Image named 10x_*)
printf "file\tseries\tsize_x\tsize_y\tphys_um\tch0\tch1\texp0_s\texp1_s\n" > "$WORK/acquisition.tsv"
for f in "$VSI"/*.vsi; do
  "$BF/showinf" -nopix -novalid -omexml "$f" 2>/dev/null | python3 -I -c '
import re, sys
t = sys.stdin.read(); name = sys.argv[1]
m = re.search(r"<Image ID=\"Image:(\d+)\" Name=\"10x[^\"]*\">(.*?)</Image>", t, re.S)
b = m.group(2)
px = re.search(r"<Pixels [^>]*>", b).group(0)
g = lambda k: re.search(r" " + k + r"=\"([^\"]+)\"", px).group(1)
ch = re.findall(r"<Channel [^>]*Name=\"([^\"]+)\"", b)
ex = re.findall(r"ExposureTime=\"([^\"]+)\"", b)
# probes are picked by name: csb327 scans carry DAPI as channel 0. The plane indices are
# written only for scans with more than the two probe channels (csb177 output unchanged).
i, j = ch.index("FITC"), ch.index("Cy3")
row = [name, m.group(1), g("SizeX"), g("SizeY"), g("PhysicalSizeX"), ch[i], ch[j], ex[i], ex[j]]
print("\t".join(row + ([str(i), str(j)] if len(ch) > 2 else [])))
' "$(basename "$f" .vsi)" >> "$WORK/acquisition.tsv"
done
# name the two plane-index columns when present
awk -F'\t' 'NR==2{exit !(NF==11)}' "$WORK/acquisition.tsv" && sed -i '1s/$/\tplane0\tplane1/' "$WORK/acquisition.tsv"
echo "exported $(ls "$OUT"/*.ome.tif | wc -l) slides to $OUT"
