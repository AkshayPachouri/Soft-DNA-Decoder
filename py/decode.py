"""Decoder: reads (one per line) -> clusters -> soft consensus -> index -> bit LLRs -> LDPC -> file.
usage: decode.py reads.txt out.bin nbytes [rate] [mode soft|hard] [temp]"""
import sys, time, numpy as np
from collections import defaultdict
from common import seqs_to_arr, consensus
from codec import Params, L, IDX_NT, CHK_NT, PAY_NT, PAY_BITS, IDX_POS, PAY_POS, idx_unscramble, chk_table
from ldpc import decode as ldec

def kmers(a, k):
    if len(a) < k: return np.zeros(0, np.int64)
    v = np.zeros(len(a)-k+1, np.int64)
    for j in range(k): v = (v << 2) | a[j:len(a)-k+1+j].astype(np.int64)
    return v

def cluster(ra, k=12, seed_reads=4, min_votes=3):
    """greedy k-mer voting. returns list of lists of read indices"""
    table = {}; clusters = []; nseed = []
    for ri, a in enumerate(ra):
        km = kmers(a, k); votes = defaultdict(int)
        for x in km.tolist():
            c = table.get(x)
            if c is not None: votes[c] += 1
        best = max(votes.items(), key=lambda t: t[1]) if votes else (None, 0)
        if best[1] >= min_votes:
            c = best[0]; clusters[c].append(ri)
            if nseed[c] < seed_reads:
                nseed[c] += 1
                for x in km.tolist(): table.setdefault(x, c)
        else:
            c = len(clusters); clusters.append([ri]); nseed.append(1)
            for x in km.tolist(): table.setdefault(x, c)
    return clusters

def reassign(ra, drafts, k=14, min_votes=3, return_unassigned=False):
    table = {}
    for c, d in enumerate(drafts):
        for x in kmers(d, k).tolist(): table.setdefault(x, c)
    out = [[] for _ in drafts]; unassigned = 0; un_idx = []
    for ri, a in enumerate(ra):
        votes = defaultdict(int)
        for x in kmers(a, k).tolist():
            c = table.get(x)
            if c is not None: votes[c] += 1
        if votes:
            c, v = max(votes.items(), key=lambda t: t[1])
            if v >= min_votes: out[c].append(ri); continue
        unassigned += 1; un_idx.append(ri)
    return (out, un_idx) if return_unassigned else (out, unassigned)

def lse(a, b): m = np.maximum(a, b); return m + np.log(np.exp(a-m) + np.exp(b-m))

def main():
    reads_f, out_f, nbytes = sys.argv[1], sys.argv[2], int(sys.argv[3])
    rate = float(sys.argv[4]) if len(sys.argv) > 4 else 0.9
    mode = sys.argv[5] if len(sys.argv) > 5 else 'soft'
    temp = float(sys.argv[6]) if len(sys.argv) > 6 else 0.18
    clip = float(sys.argv[7]) if len(sys.argv) > 7 else 1e9
    P = Params(nbytes, rate=rate)
    T0 = time.time()
    reads = [l.strip() for l in open(reads_f) if l.strip()]
    ra = [a for a in seqs_to_arr(reads)]
    cl = cluster(ra)
    big = [c for c in cl if len(c) >= 2]
    t1 = time.time()
    dr, _, _ = consensus([[ra[i] for i in c[:12]] for c in big], L, maxreads=12)
    drafts = list(dr)
    for rnd in range(2):
        cl2, unas_idx = reassign(ra, drafts, return_unassigned=True)
        if len(unas_idx) < 50: break
        sub = [ra[i] for i in unas_idx]
        clu = cluster(sub, min_votes=2)
        newc = [[unas_idx[j] for j in c] for c in clu if len(c) >= 2]
        if not newc: break
        d2, _, _ = consensus([[ra[i] for i in c[:12]] for c in newc], L, maxreads=12)
        drafts += list(d2)
    unas = len(unas_idx)
    cl2 = [c for c in cl2 if len(c) > 0]
    t2 = time.time()
    dr, ll, nused = consensus([[ra[i] for i in c] for c in cl2], L, maxreads=60)
    t3 = time.time()
    # index decoding with checksum; collisions keep the cluster with most reads
    ct = chk_table()
    w = 4 ** np.arange(IDX_NT-1, -1, -1)
    owner = {}
    bad_idx = 0
    for c in range(len(cl2)):
        idxv = int((dr[c, IDX_POS:IDX_POS+IDX_NT].astype(np.int64) * w).sum())
        chkv = int(dr[c, IDX_POS+IDX_NT] * 4 + dr[c, IDX_POS+IDX_NT+1])
        i = idx_unscramble(idxv)
        if ct[idxv] != chkv or i >= P.noligos: bad_idx += 1; continue
        if i not in owner or nused[c] > nused[owner[i]]: owner[i] = c
    # bit LLRs (positive => bit 0)
    llr = np.zeros((P.noligos, PAY_BITS), np.float32)
    for i, c in owner.items():
        g = ll[c, PAY_POS] * temp     # (PAY_NT,4) for A,C,G,T = 00,01,10,11
        if mode == 'hard':
            h = g.argmax(1); g = np.full_like(g, -1e9); g[np.arange(PAY_NT), h] = 0; g = np.maximum(g, np.log(0.01/3))
        b1 = lse(g[:, 0], g[:, 1]) - lse(g[:, 2], g[:, 3])
        b0 = lse(g[:, 0], g[:, 2]) - lse(g[:, 1], g[:, 3])
        llr[i, 0::2] = b1; llr[i, 1::2] = b0
    import os
    if os.environ.get('DESIGNS'):
        from common import seqs_to_arr as s2a
        des = np.array(s2a([l.strip() for l in open(os.environ['DESIGNS']) if l.strip()]))
        present = np.zeros(P.noligos, bool); wrong_oligo = 0; wrong_bases = 0
        for i, c in owner.items():
            present[i] = True; e = int((dr[c] != des[i]).sum()); wrong_bases += e; wrong_oligo += e > 0
        print(f"DIAG erased_oligos {P.noligos-present.sum()} wrong_oligos {wrong_oligo} wrong_bases {wrong_bases} of {present.sum()*L}")
    llr = np.clip(llr, -clip, clip).ravel()
    llr = np.where(P.keystream() == 1, -llr, llr)
    cw_llr = llr[P.perm()[:P.coded]].reshape(P.nblocks, P.n)
    out, ok = ldec(cw_llr, P.n, P.k, P.seed, P.f8, maxit=100, alpha=0)
    t4 = time.time()
    info = out[:, :P.k].ravel()
    by = np.packbits(info[:8*(nbytes+8)]).tobytes()
    n_hdr = int.from_bytes(by[:8], 'little')
    open(out_f, 'wb').write(by[8:8+nbytes])
    print(f"RESULT ok={int(ok.all())} reads {len(ra)} clusters1 {len(cl)} big {len(big)} clusters2 {len(cl2)} unassigned {unas} "
          f"index_ok {len(owner)}/{P.noligos} bad_index {bad_idx} ldpc_ok {ok.sum()}/{P.nblocks} hdr_len {n_hdr} "
          f"times cluster {t1-T0:.1f}s reassign {t2-t1:.1f}s consensus {t3-t2:.1f}s ldpc {t4-t3:.1f}s total {t4-T0:.1f}s")

if __name__ == '__main__': main()
