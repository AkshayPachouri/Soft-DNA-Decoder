import ctypes, numpy as np, os
_l = ctypes.CDLL(os.environ.get("LDPC_LIB", os.path.join(os.path.dirname(os.path.abspath(__file__)), "..", "build", "libldpc.so")))
P = np.ctypeslib.ndpointer
_l.ldpc_encode.argtypes=[ctypes.c_int,ctypes.c_int,ctypes.c_ulong,ctypes.c_double,P(np.uint8),P(np.uint8),ctypes.c_int]
_l.ldpc_decode.argtypes=[ctypes.c_int,ctypes.c_int,ctypes.c_ulong,ctypes.c_double,P(np.float32),P(np.uint8),P(np.int32),ctypes.c_int,ctypes.c_int,ctypes.c_float]
def encode(info, n, k, seed=1, f8=0.0):
    nb = info.size//k; cw = np.zeros(nb*n, np.uint8); _l.ldpc_encode(n,k,seed,f8,np.ascontiguousarray(info,np.uint8),cw,nb); return cw.reshape(nb,n)
def decode(llr, n, k, seed=1, f8=0.0, maxit=80, alpha=0.8):
    nb = llr.size//n; out=np.zeros(nb*n,np.uint8); ok=np.zeros(nb,np.int32)
    _l.ldpc_decode(n,k,seed,f8,np.ascontiguousarray(llr,np.float32).ravel(),out,ok,nb,maxit,alpha); return out.reshape(nb,n), ok
