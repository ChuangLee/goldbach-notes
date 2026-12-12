"""Input: lists of pairs of opaque IDs. No coordinates or world weights."""
import ctypes as ct
import os
import numpy as np


def run(n,letters,limit=32):
    call=ct.CDLL(os.environ['FUSE']).fuse
    call.argtypes=[ct.c_int,ct.c_int,ct.c_void_p,ct.c_void_p,ct.c_void_p,ct.c_int,ct.c_void_p]
    call.restype=ct.c_int
    seeds=[]
    for L in letters:
        ids=[int(x)*n+int(y) for x,y in L]
        seeds.extend((ids[0],j) for j in ids[1:])
    seeds=np.array(seeds,np.int32)
    s=np.empty((n,n),np.int32)
    d=np.empty_like(s)
    h=np.empty((limit,3),np.int64)
    t=call(n,len(seeds),seeds.ctypes.data,s.ctypes.data,d.ctypes.data,limit,h.ctypes.data)
    return s,d,h[:t].tolist()
