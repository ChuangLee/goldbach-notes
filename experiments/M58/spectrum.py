"""Trace/determinant filters of a four-edge cycle. Numpy int64; no floating ranks."""
from itertools import product
from pathlib import Path
import json
import numpy as np

HERE = Path(__file__).resolve().parent
J = np.array([[1,-1,0],[0,0,1],[0,1,-1]],dtype=np.int64)
TYPES = [(0,)*5,(0,0,0,0,1),(0,0,0,1,1),(0,1,2,2,2),(0,1,1,2,2)]


def det(a):
    x,y,z = np.moveaxis(a,-2,0)
    return sum(x[...,i]*(y[...,(i+1)%3]*z[...,(i+2)%3]-
                         y[...,(i+2)%3]*z[...,(i+1)%3]) for i in range(3))


def loop(edges):
    return edges[:,0] @ edges[:,1] @ edges[:,2] @ edges[:,3]


def spectral(edges):
    M = loop(edges)
    t = M.trace(axis1=1,axis2=2)
    s = (M @ M).trace(axis1=1,axis2=2)
    assert np.all((t*t-s)%2==0)
    # Each edge entry has magnitude at most 5. Take determinants before multiplication.
    return np.column_stack((t,(t*t-s)//2,det(edges).prod(axis=1)))


def partitions():
    # Restricted growth strings, quotient each column by its own S3.
    return [w for w in product(range(3),repeat=5)
            if all(x<=1+max(w[:j],default=-1) for j,x in enumerate(w))]


def no_pairs():
    W = partitions()
    assert len(W)==41 and sum(2 in v for v in W)==25
    A = np.eye(3,dtype=np.int64)[W]
    pair = A[:,None].transpose(0,1,3,2) @ A[None,:]
    rest = np.array(list(product(range(len(W)),repeat=3)))
    for first in TYPES:
        cols = np.column_stack((np.full(len(rest),W.index(first)),rest))
        yield cols,pair[cols,np.roll(cols,-1,axis=1)]


def catalogue():
    spectra = set()
    seen = 0
    witnesses = {}
    W = partitions()
    for cols,E in no_pairs():
        s = spectral(E)
        seen += len(cols)
        spectra.update(map(tuple,s.tolist()))
        for label,mask in [('trace_only',s[:,0]==10),('det_only',s[:,2]==2),
                           ('trace_nine',(s[:,2]==2)&(s[:,0]==9))]:
            if label in witnesses or not mask.any():
                continue
            j = int(mask.argmax())
            witnesses[label]=dict(columns=[W[i] for i in cols[j]],spectrum=s[j].tolist())
    assert all(t!=10 or d!=2 for t,_,d in spectra)
    return dict(order=['trace','second','det'],representatives=seen,count=len(spectra),
                nonsingular_pairs=len({(t,d) for t,_,d in spectra if d}),
                det_two_traces=sorted({t for t,_,d in spectra if d==2}),
                controls=witnesses,values=sorted(spectra))


if __name__=='__main__':
    print(json.dumps(catalogue(),separators=(',',':')))
