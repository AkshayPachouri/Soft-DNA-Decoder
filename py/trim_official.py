"""Turn the official dt4dds-challenges paired output (txt) into one read per molecule:
R1 cut at the Illumina adapter (<=2 mismatches), then shuffled. R2 is not used (it re-reads the same
molecule, so pooling it would double-count synthesis errors).
usage: trim_official.py R1.txt out.txt seed"""
import sys, numpy as np
AD = "AGATCGGAAGAGC"
def cut(r):
    i = r.find(AD)
    if i >= 0: return r[:i]
    for p in range(20, len(r)-len(AD)+1):
        if sum(a != b for a, b in zip(r[p:p+13], AD)) <= 2: return r[:p]
    return r[:90]
reads = [cut(l.strip()) for l in open(sys.argv[1]) if l.strip()]
reads = [r for r in reads if len(r) >= 30]
rng = np.random.default_rng(int(sys.argv[3])); order = rng.permutation(len(reads))
open(sys.argv[2], 'w').write('\n'.join(reads[i] for i in order) + '\n')
L = np.array([len(r) for r in reads]); print(f"reads {len(reads)} len mean {L.mean():.1f} min {L.min()} max {L.max()}")
