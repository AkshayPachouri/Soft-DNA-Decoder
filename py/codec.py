"""Soft-decision DNA storage codec for the DT4DDS photolithography challenge (80-nt oligos).
Layout per oligo: [payload 34 nt][index 10 nt][check 2 nt][payload 34 nt] (index in the middle: every read covers it)
Payload bits = interleaved, scrambled IRA-LDPC codewords. No constant regions."""
import numpy as np, hashlib
L, IDX_NT, CHK_NT = 80, 10, 2
PAY_NT = L - IDX_NT - CHK_NT
PAY_BITS = 2*PAY_NT
IDX_POS = 34
PAY_POS = np.r_[0:IDX_POS, IDX_POS+IDX_NT+CHK_NT:L]
A = np.frombuffer(b"ACGT", np.uint8)
SCR_MUL = 0x9E3B5   # odd -> bijection on 20-bit indices
MASK20 = (1 << 20) - 1

def idx_scramble(i): return (i * SCR_MUL) & MASK20
INV_MUL = pow(SCR_MUL, -1, 1 << 20)
def idx_unscramble(v): return (v * INV_MUL) & MASK20
def chk(v):  # 4-bit check of the 20-bit field
    return int.from_bytes(hashlib.blake2b(int(v).to_bytes(3, 'little'), digest_size=2).digest(), 'little') & 15
CHK_TAB = None
def chk_table():
    global CHK_TAB
    if CHK_TAB is None:
        CHK_TAB = np.array([chk(v) for v in range(1 << 20)], np.uint8)
    return CHK_TAB

def bits_to_bases(bits):  # bits (...,2k) -> bases (...,k), MSB first
    b = bits.reshape(*bits.shape[:-1], -1, 2); return (b[..., 0] << 1) | b[..., 1]
def int_to_bases(v, nt):
    return np.array([(v >> (2*(nt-1-j))) & 3 for j in range(nt)], np.uint8)

class Params:
    def __init__(self, nbytes, n=32768, rate=0.9, f8=0.15, seed=7, group=0):
        """group>0 adds an outer layer: CRC32 in every data block and one XOR parity block per `group` data blocks."""
        self.nbytes, self.n, self.f8, self.seed, self.group = nbytes, n, f8, seed, group
        self.k = int(round(n*rate))
        info_bits = 8*(nbytes + 8)
        if group:
            self.pay = self.k - 32
            self.ndata = -(-info_bits // self.pay)
            self.ngroups = -(-self.ndata // group)
            self.nblocks = self.ndata + self.ngroups
        else:
            self.nblocks = -(-info_bits // self.k)
        self.coded = self.nblocks * n
        self.noligos = -(-self.coded // PAY_BITS)
        self.slots = self.noligos * PAY_BITS
        assert self.noligos <= (1 << 20)
    def rate_bits_per_nt(self): return 8*self.nbytes / (self.noligos * L)
    def perm(self):
        return np.random.default_rng(self.seed).permutation(self.slots)
    def keystream(self):
        return np.random.default_rng(self.seed + 1).integers(0, 2, self.slots, dtype=np.uint8)

def crc_bits(payload_blocks):
    import zlib
    out = np.zeros((payload_blocks.shape[0], 32), np.uint8)
    for i, row in enumerate(payload_blocks):
        c = zlib.crc32(np.packbits(row).tobytes())
        out[i] = np.unpackbits(np.frombuffer(c.to_bytes(4, 'big'), np.uint8))
    return out

def outer_info(bits, P):
    """payload bits -> (nblocks, k) info matrix with CRC32 per data block and XOR parity blocks"""
    pay = np.zeros(P.ndata*P.pay, np.uint8); pay[:bits.size] = bits
    pay[bits.size:] = np.random.default_rng(P.seed+2).integers(0, 2, pay.size-bits.size)
    pay = pay.reshape(P.ndata, P.pay)
    data = np.concatenate([pay, crc_bits(pay)], 1)
    par = np.zeros((P.ngroups, P.k), np.uint8)
    for g in range(P.ngroups):
        par[g] = np.bitwise_xor.reduce(data[g*P.group:(g+1)*P.group], axis=0)
    return np.concatenate([data, par], 0)

def encode(data: bytes, P: Params):
    from ldpc import encode as lenc
    hdr = len(data).to_bytes(8, 'little')
    bits = np.unpackbits(np.frombuffer(hdr + data, np.uint8))
    if P.group:
        info = outer_info(bits, P).ravel()
    else:
        info = np.zeros(P.nblocks*P.k, np.uint8); info[:bits.size] = bits
        # pad with pseudo-random bits so the tail is not all zeros
        info[bits.size:] = np.random.default_rng(P.seed+2).integers(0, 2, info.size-bits.size)
    cw = lenc(info, P.n, P.k, P.seed, P.f8).ravel()
    slots = np.random.default_rng(P.seed+3).integers(0, 2, P.slots, dtype=np.uint8)
    slots[P.perm()[:cw.size]] = cw
    slots ^= P.keystream()
    pay = bits_to_bases(slots.reshape(P.noligos, PAY_BITS))
    out = []
    ct = chk_table()
    for i in range(P.noligos):
        v = idx_scramble(i)
        seq = np.concatenate([pay[i][:IDX_POS], int_to_bases(v, IDX_NT), int_to_bases(int(ct[v]), CHK_NT), pay[i][IDX_POS:]])
        out.append(A[seq].tobytes().decode())
    return out

def outer_decode(info_blocks, ok, P):
    """info_blocks (nblocks,k) from LDPC, ok flags -> payload bits, number of repaired blocks, failed groups"""
    data = info_blocks[:P.ndata].copy(); par = info_blocks[P.ndata:]
    good = ok[:P.ndata].astype(bool) & (crc_bits(data[:, :P.pay]) == data[:, P.pay:]).all(1)
    fixed = 0; failed = 0
    for g in range(P.ngroups):
        idx = np.arange(g*P.group, min((g+1)*P.group, P.ndata)); bad = idx[~good[idx]]
        if len(bad) == 0: continue
        if len(bad) == 1 and ok[P.ndata+g]:
            others = idx[idx != bad[0]]
            rec = par[g] ^ np.bitwise_xor.reduce(data[others], axis=0) if len(others) else par[g].copy()
            if (crc_bits(rec[None, :P.pay]) == rec[P.pay:]).all():
                data[bad[0]] = rec; fixed += 1; continue
        failed += 1
    return data[:, :P.pay].ravel(), fixed, failed
