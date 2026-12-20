"""Back end: dnadec cluster file -> index -> bit LLRs -> LDPC -> file (vectorised).
usage: backend.py clusters.bin out.bin nbytes rate [temp=0.18] [clip=6] [designs.txt for diagnostics]"""
import sys, time, os, numpy as np
from codec import Params, L, IDX_NT, CHK_NT, PAY_NT, PAY_BITS, IDX_POS, PAY_POS, idx_unscramble, chk_table, INV_MUL, MASK20
from ldpc import decode as ldec
T0 = time.time()
fn, outf, nbytes, rate = sys.argv[1], sys.argv[2], int(sys.argv[3]), float(sys.argv[4])
temp = float(sys.argv[5]) if len(sys.argv) > 5 else 0.18; clip = float(sys.argv[6]) if len(sys.argv) > 6 else 6.0
import os
GROUP = int(os.environ.get('GROUP', '0'))
P = Params(nbytes, rate=rate, group=GROUP)
raw = np.fromfile(fn, np.uint8)
ncl = int(raw[:4].view(np.int32)[0]); rec = 4 + L + 16*L
body = raw[4:4+ncl*rec].reshape(ncl, rec)
nu = body[:, :4].copy().view(np.int32).ravel()
dr = body[:, 4:4+L].astype(np.int64)
ll = body[:, 4+L:].copy().view(np.float32).reshape(ncl, L, 4)
w = 4 ** np.arange(IDX_NT-1, -1, -1)
idxv = (dr[:, IDX_POS:IDX_POS+IDX_NT] * w).sum(1)
chkv = dr[:, IDX_POS+IDX_NT]*4 + dr[:, IDX_POS+IDX_NT+1]
ct = chk_table()
i_oligo = (idxv * INV_MUL) & MASK20
good = (ct[idxv] == chkv) & (i_oligo < P.noligos)
gi = np.where(good)[0]
order = gi[np.lexsort((-nu[gi], i_oligo[gi]))]          # by oligo index, most reads first
first = np.ones(order.size, bool); first[1:] = i_oligo[order][1:] != i_oligo[order][:-1]
own = order[first]; oid = i_oligo[own]
g = ll[own][:, PAY_POS, :].astype(np.float64) * temp      # (n, PAY_NT, 4)
def lse(a, b): m = np.maximum(a, b); return m + np.log(np.exp(a-m) + np.exp(b-m))
llr = np.zeros((P.noligos, PAY_BITS), np.float32)
llr[oid, 0::2] = lse(g[..., 0], g[..., 1]) - lse(g[..., 2], g[..., 3])
llr[oid, 1::2] = lse(g[..., 0], g[..., 2]) - lse(g[..., 1], g[..., 3])
if len(sys.argv) > 7:
    from common import seqs_to_arr
    des = np.array(seqs_to_arr([l.strip() for l in open(sys.argv[7]) if l.strip()]))
    wrong = (dr[own] != des[oid]).any(1)
    print(f"DIAG erased_oligos {P.noligos-own.size} wrong_oligos {int(wrong.sum())} wrong_bases {int((dr[own] != des[oid]).sum())}")
llr = np.clip(llr, -clip, clip).ravel()
llr = np.where(P.keystream() == 1, -llr, llr)
cw_llr = llr[P.perm()[:P.coded]].reshape(P.nblocks, P.n)
T1 = time.time()
out, ok = ldec(cw_llr, P.n, P.k, P.seed, P.f8, maxit=100, alpha=0)
T2 = time.time()
if GROUP:
    from codec import outer_decode
    info, nfix, nfail = outer_decode(out[:, :P.k], ok, P)
    print(f"OUTER repaired_blocks {nfix} failed_groups {nfail}")
    ok = np.array([nfail == 0])
else:
    info = out[:, :P.k].ravel()
by = np.packbits(info[:8*(nbytes+8)]).tobytes()
open(outf, 'wb').write(by[8:8+nbytes])
print(f"RESULT ok={int(ok.all())} clusters {ncl} bad_index {int((~good).sum())} oligos_found {own.size}/{P.noligos} "
      f"ldpc_ok {int(ok.sum())}/{P.nblocks} hdr_len {int.from_bytes(by[:8],'little')} times prep {T1-T0:.1f}s ldpc {T2-T1:.1f}s")
