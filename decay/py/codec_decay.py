"""Codec for the DT4DDS decay challenge. Oligo = [payload M nt][index 18 nt][payload L-18-M nt].
Index = 20-bit scrambled oligo number + 16-bit CRC-CCITT (init 0x1D0F). No constant regions."""
import numpy as np, binascii, os, sys
sys.path.insert(0, os.path.join(os.path.dirname(os.path.abspath(__file__)), '..', '..', 'py'))
import codec as C
L = int(os.environ.get('DL', '150'))
IDX_NT = 18
M = (L - IDX_NT) // 2
PAY_NT = L - IDX_NT
PAY_BITS = 2*PAY_NT
PAY_POS = np.r_[0:M, M+IDX_NT:L]
A = C.A
def crc16(v): return binascii.crc_hqx(int(v).to_bytes(3, 'big'), 0x1D0F)
def idx_bases(i):
    v = C.idx_scramble(i); w = (v << 16) | crc16(v)
    return C.int_to_bases(w, IDX_NT)
class Params(C.Params):
    def __init__(self, nbytes, n=32768, rate=0.9, f8=0.15, seed=7, group=0):
        self.nbytes, self.n, self.f8, self.seed, self.group = nbytes, n, f8, seed, group
        self.k = int(round(n*rate)); info_bits = 8*(nbytes + 8)
        if group:
            self.pay = self.k - 32; self.ndata = -(-info_bits // self.pay)
            self.ngroups = -(-self.ndata // group); self.nblocks = self.ndata + self.ngroups
        else:
            self.nblocks = -(-info_bits // self.k)
        self.coded = self.nblocks * n
        self.noligos = -(-self.coded // PAY_BITS); self.slots = self.noligos * PAY_BITS
        assert self.noligos <= (1 << 20)
    def rate_bits_per_nt(self): return 8*self.nbytes / (self.noligos * L)
def encode(data, P):
    from ldpc import encode as lenc
    bits = np.unpackbits(np.frombuffer(len(data).to_bytes(8, 'little') + data, np.uint8))
    if P.group: info = C.outer_info(bits, P).ravel()
    else:
        info = np.zeros(P.nblocks*P.k, np.uint8); info[:bits.size] = bits
        info[bits.size:] = np.random.default_rng(P.seed+2).integers(0, 2, info.size-bits.size)
    cw = lenc(info, P.n, P.k, P.seed, P.f8).ravel()
    slots = np.random.default_rng(P.seed+3).integers(0, 2, P.slots, dtype=np.uint8)
    slots[P.perm()[:cw.size]] = cw; slots ^= P.keystream()
    pay = C.bits_to_bases(slots.reshape(P.noligos, PAY_BITS))
    return [A[np.concatenate([pay[i][:M], idx_bases(i), pay[i][M:]])].tobytes().decode() for i in range(P.noligos)]
if __name__ == '__main__':
    data = open(sys.argv[1], 'rb').read(); rate = float(sys.argv[3]); group = int(sys.argv[4]) if len(sys.argv) > 4 else 0
    P = Params(len(data), rate=rate, group=group); seqs = encode(data, P)
    open(sys.argv[2], 'w').write('\n'.join(seqs) + '\n')
    print(f"bytes {len(data)} oligos {P.noligos} L {L} blocks {P.nblocks} code rate {P.rate_bits_per_nt():.4f} bit/nt")
