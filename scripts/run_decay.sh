#!/bin/bash
# Decode official dt4dds-challenges decay reads and time it.
# usage: scripts/run_decay.sh R1.txt designs.txt original.bin [rate=0.90] [group=100]
# Encode first with: cd decay/py && python3 codec_decay.py original.bin designs.txt 0.90 100
# designs.txt is only used to count oligos; original.bin only to compare at the end.
set -e
HERE="$(cd "$(dirname "${BASH_SOURCE[0]}")/.." && pwd)"
R1=$1; DES=$2; ORIG=$3; RATE=${4:-0.90}; GROUP=${5:-100}
OUT=$(mktemp -d)
NBYTES=$(stat -c %s "$ORIG"); NOL=$(wc -l < "$DES")
S=$(date +%s.%N)
"$HERE/build/kdec" "$R1" "$OUT/llr.bin" "$NOL" 150 23 0 12
(cd "$HERE/decay/py" && GROUP=$GROUP python3 backend_decay.py "$OUT/llr.bin" "$OUT/out.bin" "$NBYTES" "$RATE")
E=$(date +%s.%N)
if cmp -s "$ORIG" "$OUT/out.bin"; then echo "BYTE-IDENTICAL in $(echo "$E-$S" | bc) s"; else echo "FAILED after $(echo "$E-$S" | bc) s"; fi
echo "decoded file: $OUT/out.bin"
