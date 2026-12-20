"""kdec output (int8 bit LLRs per oligo payload, scale 8) -> LDPC -> file. usage: backend_decay.py llr.bin out.bin nbytes rate [scale]"""
import sys, os, time, numpy as np
from codec_decay import Params, PAY_BITS
import codec as C
from ldpc import decode as ldec
T0 = time.time()
fn, outf, nbytes, rate = sys.argv[1], sys.argv[2], int(sys.argv[3]), float(sys.argv[4])
sc = float(sys.argv[5]) if len(sys.argv) > 5 else 1.0
GROUP = int(os.environ.get('GROUP', '0'))
P = Params(nbytes, rate=rate, group=GROUP)
raw = np.fromfile(fn, np.int8)
hdr = raw[:8].view(np.int32); N, PB = int(hdr[0]), int(hdr[1]); assert PB == PAY_BITS and N == P.noligos, (N, PB, P.noligos)
llr = raw[8:8+N*PB].astype(np.float32) * (sc/8.0)
llr = np.where(P.keystream() == 1, -llr, llr)
cw = llr[P.perm()[:P.coded]].reshape(P.nblocks, P.n)
T1 = time.time()
out, ok = ldec(cw, P.n, P.k, P.seed, P.f8, maxit=100, alpha=0)
T2 = time.time()
if GROUP:
    info, nfix, nfail = C.outer_decode(out[:, :P.k], ok, P); print(f"OUTER repaired_blocks {nfix} failed_groups {nfail}")
else: info = out[:, :P.k].ravel()
by = np.packbits(info[:8*(nbytes+8)]).tobytes(); open(outf, 'wb').write(by[8:8+nbytes])
print(f"RESULT ldpc_ok {int(ok.sum())}/{P.nblocks} hdr_len {int.from_bytes(by[:8],'little')} erased_bits {(raw[8:]==0).mean():.4f} prep {T1-T0:.1f}s ldpc {T2-T1:.1f}s")
