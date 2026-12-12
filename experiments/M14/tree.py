"""Find the first empty width for shared support across all interval scales."""
import ctypes as ct
import json
import math
import os
import sys
from band import Band,np

call=ct.CDLL(os.environ['TREE_LIB']).frontier
call.argtypes=[ct.c_int]*3+[ct.c_double]*2+[ct.c_int]+[ct.c_void_p]*2
call.restype=ct.c_int


def status(b,k,cap,D,tau):
    H=2*math.isqrt(b.N)
    assert b.N%(2*H)==0 and b.N&(b.N-1)==0
    p=b.P.astype(np.int32)
    v=np.zeros(3)
    ok=call(b.N,H,k,cap,tau if D=='A' else -tau*b.G,b.n,p.ctypes.data,v.ctypes.data)
    if ok<0:
        raise RuntimeError((b.N,k,cap,D,tau))
    return ok,dict(upper=None if v[0]<0 else float(v[0]),width=int(v[1]),root=int(v[2]))


def front(b,cap,D,tau):
    lo,hi=1,b.N//2
    while hi-lo>1:
        k=(hi+lo)//2
        if status(b,k,cap,D,tau)[0]:
            lo=k
        else:
            hi=k
    ok,x=status(b,lo,cap,D,tau)
    stop,y=status(b,hi,cap,D,tau)
    assert ok and not stop
    return dict(N0=b.N,D=D,tau=tau,cap=cap,first_excluded=hi,
                target=float(b.n-b.tol(D,tau)[0]),prev=x,excluded=y)


if __name__=='__main__':
    b=Band(int(sys.argv[1]))
    for tag in sys.argv[2:]:
        for cap in [2.,2.5,3.,4.,float(b.n)]:
            print(json.dumps(front(b,cap,tag[0],int(tag[1]))),flush=True)
