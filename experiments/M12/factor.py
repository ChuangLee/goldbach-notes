"""Optional sparse Cholesky in Accelerate. Fall back to SuperLU."""
import os
import ctypes as ct
import weakref
import numpy as np
from scipy import sparse as sp
from scipy.sparse.linalg import splu

lib=None
if os.getenv('M12_ACC'):
    lib=ct.CDLL(os.environ['M12_ACC'])
    lib.factor.argtypes=[ct.c_int,ct.c_void_p,ct.c_void_p,ct.c_void_p]
    lib.factor.restype=ct.c_void_p
    lib.solve_into.argtypes=[ct.c_void_p,ct.c_int,ct.c_void_p]
    lib.solve_into.restype=None
    lib.dispose_factor.argtypes=[ct.c_void_p]
    lib.dispose_factor.restype=None


class Accelerate:
    def __init__(self,Q):
        a=sp.tril(Q,format='csc')
        a.sort_indices()
        self.ptr=np.ascontiguousarray(a.indptr,dtype=np.int64)
        self.index=np.ascontiguousarray(a.indices,dtype=np.int32)
        self.data=np.ascontiguousarray(a.data,dtype=np.float64)
        self.n=a.shape[0]
        self.h=lib.factor(self.n,self.ptr.ctypes.data,self.index.ctypes.data,self.data.ctypes.data)
        if not self.h:
            raise np.linalg.LinAlgError('Cholesky')
        weakref.finalize(self,lib.dispose_factor,self.h)

    def solve(self,rhs):
        x=np.array(rhs,dtype=np.float64,order='C',copy=True)
        assert x.shape==(self.n,)
        lib.solve_into(self.h,self.n,x.ctypes.data)
        return x


def factor(Q):
    if lib:
        try:
            return Accelerate(Q)
        except np.linalg.LinAlgError:
            pass
    return splu(Q,permc_spec='NATURAL',diag_pivot_thresh=0,options=dict(SymmetricMode=True,Equil=False))
