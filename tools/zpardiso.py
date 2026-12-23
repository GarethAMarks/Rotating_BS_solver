"""Complex unsymmetric sparse LU with MKL PARDISO (mtype 13) via ctypes; scipy-splu-like interface."""
import ctypes, numpy as np, scipy.sparse as sps
from ctypes.util import find_library
import glob, sys, os

def _lib():
    p = os.environ.get('PYPARDISO_MKL_RT') or find_library('mkl_rt')
    if p is None:
        c = sorted(glob.glob(sys.prefix + '/lib*/**/*mkl_rt*', recursive=True), key=len)
        p = c[0]
    return ctypes.CDLL(p)

_L = None
I32 = ctypes.POINTER(ctypes.c_int32)

class ZPardiso:
    def __init__(self, A, iterative_refinement=2, msglvl=0, perturb=13):
        global _L
        if _L is None:
            _L = _lib(); _L.pardiso.restype = None
        A = sps.csr_matrix(A, dtype=np.complex128); A.sort_indices(); A.sum_duplicates()
        self.A = A; self.n = A.shape[0]
        self.ia = (A.indptr + 1).astype(np.int32); self.ja = (A.indices + 1).astype(np.int32)
        self.a = np.ascontiguousarray(A.data)
        self.pt = np.zeros(64, np.int64); self.iparm = np.zeros(64, np.int32)
        ip = self.iparm
        ip[0] = 1; ip[1] = 3; ip[17] = -1         # nested dissection (parallel METIS)
        ip[7] = iterative_refinement  # max refinement steps
        ip[9] = perturb; ip[10] = 1; ip[12] = 1   # pivot perturbation 10^-perturb, scaling, weighted matching
        self.msglvl = msglvl
        self._call(12, np.zeros(self.n, complex))   # analysis + factorisation
        self.nnz_lu = int(ip[17])

    def _call(self, phase, b):
        b = np.ascontiguousarray(b, dtype=np.complex128); x = np.zeros_like(b); err = ctypes.c_int32(0)
        nrhs = 1 if b.ndim == 1 else b.shape[1]
        if b.ndim == 2: b = np.asfortranarray(b); x = np.asfortranarray(x)
        _L.pardiso(self.pt.ctypes.data_as(ctypes.POINTER(ctypes.c_int64)), ctypes.byref(ctypes.c_int32(1)),
                   ctypes.byref(ctypes.c_int32(1)), ctypes.byref(ctypes.c_int32(13)), ctypes.byref(ctypes.c_int32(phase)),
                   ctypes.byref(ctypes.c_int32(self.n)), self.a.ctypes.data_as(ctypes.c_void_p),
                   self.ia.ctypes.data_as(I32), self.ja.ctypes.data_as(I32), None, ctypes.byref(ctypes.c_int32(nrhs)),
                   self.iparm.ctypes.data_as(I32), ctypes.byref(ctypes.c_int32(self.msglvl)),
                   b.ctypes.data_as(ctypes.c_void_p), x.ctypes.data_as(ctypes.c_void_p), ctypes.byref(err))
        if err.value != 0:
            raise RuntimeError('PARDISO error %d (phase %d)' % (err.value, phase))
        return x

    def solve(self, b):
        return self._call(33, b)

    def free(self):
        self._call(-1, np.zeros(self.n, complex))

    def __del__(self):
        try: self.free()
        except Exception: pass
