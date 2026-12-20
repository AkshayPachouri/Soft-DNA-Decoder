#!/bin/bash
# Decode official dt4dds-challenges photolithography reads and time it.
# usage: scripts/run_challenge.sh R1.txt designs.txt original.bin [rate=0.92] [group=100]
# designs.txt is only used to count oligos (index range check); original.bin only to compare at the end.
set -e
HERE="$(cd "$(dirname "${BASH_SOURCE[0]}")/.." && pwd)"
R1=$1; DES=$2; ORIG=$3; RATE=${4:-0.92}; GROUP=${5:-100}
OUT=$(mktemp -d)
NBYTES=$(stat -c %s "$ORIG"); NOL=$(wc -l < "$DES")
S=$(date +%s.%N)
CHKFILE=$HERE/build/chk.bin NOLIG=$NOL RETRY=0 SEEDS=2 VOTEA=3 MINA=4 VOTEB=4 DUPV=6 MINK=6 \
  "$HERE/build/dnadec" "$R1" "$OUT/clusters.bin" 80 12 0.5 1
(cd "$HERE/py" && GROUP=$GROUP python3 backend.py "$OUT/clusters.bin" "$OUT/out.bin" "$NBYTES" "$RATE" 0.18 6)
E=$(date +%s.%N)
if cmp -s "$ORIG" "$OUT/out.bin"; then echo "BYTE-IDENTICAL in $(echo "$E-$S" | bc) s"; else echo "FAILED after $(echo "$E-$S" | bc) s"; fi
echo "decoded file: $OUT/out.bin"
