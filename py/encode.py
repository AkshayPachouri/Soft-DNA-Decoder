"""usage: encode.py input.bin designs.txt [rate]"""
import sys
from codec import Params, encode
data = open(sys.argv[1], 'rb').read(); rate = float(sys.argv[3]) if len(sys.argv) > 3 else 0.9
group = int(sys.argv[4]) if len(sys.argv) > 4 else 0
P = Params(len(data), rate=rate, group=group)
seqs = encode(data, P)
open(sys.argv[2], 'w').write('\n'.join(seqs) + '\n')
print(f"bytes {len(data)} oligos {P.noligos} ldpc blocks {P.nblocks} group {group} code rate {P.rate_bits_per_nt():.4f} bit/nt")
