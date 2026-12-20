import ctypes, numpy as np, os
LIB = os.environ.get("CONS_LIB", os.path.join(os.path.dirname(os.path.abspath(__file__)), "..", "build", "libcons.so"))
_lib = ctypes.CDLL(LIB)
_lib.consensus_batch.argtypes = [ctypes.c_char_p, np.ctypeslib.ndpointer(np.int64), np.ctypeslib.ndpointer(np.int32),
    np.ctypeslib.ndpointer(np.int64), ctypes.c_int, ctypes.c_int, np.ctypeslib.ndpointer(np.int8),
    np.ctypeslib.ndpointer(np.float64), np.ctypeslib.ndpointer(np.int32), ctypes.c_int]
_lib.set_params.argtypes = [ctypes.c_double]*5
LUT = np.full(256, 0, np.int8); LUT[ord('C')]=1; LUT[ord('G')]=2; LUT[ord('T')]=3

def seqs_to_arr(lines):
    return [LUT[np.frombuffer(s.encode(), np.uint8)] for s in lines]

def consensus(clusters, L, maxreads=60):
    """clusters: list of lists of int8 arrays. returns draft (nc,L) int8, ll (nc,L,4) natural-log likelihoods, nused"""
    nc = len(clusters)
    lens = [len(r) for c in clusters for r in c]
    R = np.concatenate([r for c in clusters for r in c]).astype(np.int8) if lens else np.zeros(1, np.int8)
    ln = np.array(lens, np.int32); off = np.zeros(len(lens), np.int64); off[1:] = np.cumsum(ln[:-1])
    co = np.zeros(nc+1, np.int64); co[1:] = np.cumsum([len(c) for c in clusters])
    draft = np.zeros(nc*L, np.int8); ll = np.zeros(nc*L*4, np.float64); nused = np.zeros(nc, np.int32)
    _lib.consensus_batch(R.tobytes(), off, ln, co, nc, L, draft, ll, nused, maxreads)
    return draft.reshape(nc, L), ll.reshape(nc, L, 4), nused
