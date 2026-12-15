"""Solve the original one-quota control, restoring the discarded simultaneous edges."""
import json,sys
from pathlib import Path
import numpy as np
from scipy.sparse import csr_matrix
from scipy.sparse.csgraph import maximum_bipartite_matching

from tables import HERE,higher,data,sources,addresses,empty


def independent(n,m,left,right):
    """König certificate: independent set and matching sizes add to n+m."""
    if not len(left):
        return np.ones(n,bool),np.ones(m,bool),0
    graph=csr_matrix((np.ones(len(left),np.int8),(left,right)),shape=(n,m))
    match=maximum_bipartite_matching(graph,perm_type='column')
    a=match<0
    b=np.zeros(m,bool)
    matched=~a
    k=int(matched.sum())
    assert len(match)==n and np.unique(match[matched]).size==k
    assert graph[np.flatnonzero(matched),match[matched]].sum()==k
    inverse=np.full(m,-1,np.int32)
    inverse[match[matched]]=np.flatnonzero(matched)
    while True:
        more=right[a[left]&~b[right]]
        if not len(more):
            break
        b[more]=True
        assert np.all(inverse[more]>=0)
        a[inverse[more]]=True
    assert not np.any(a[left]&~b[right]) and a.sum()+np.count_nonzero(~b)+k==n+m
    return a,~b,k


def solve(row):
    x,P,A,J,b,j,nums=data(row)
    assert all(s%3==0 for s in nums)
    y=np.flatnonzero(A).astype(np.int32)
    assert np.all(y%3!=0)
    sides=[y[y%3==r] for r in (1,2)]
    left,right=sides
    name=np.full(P.size,-1,np.int32)
    name[right]=np.arange(len(right))
    edges=[]
    for s in nums:
        t=s-left
        i=np.flatnonzero((t>=x//2)&(name[t]>=0)).astype(np.int32)
        edges.append((i,name[t[i]]))
    def incidence(v):
        w=np.zeros(len(v),dtype=np.uint16)
        for i,s in enumerate(nums):
            t=s-v
            low=(0<t)&(t<x//2)&P[t]
            w[low]|=1<<i
        return w
    lo,hi=map(incidence,sides)
    full=(1<<len(nums))-1
    count={}
    valid=[]
    invalid=[]
    for mask in sorted(range(full+1),key=lambda q:(q.bit_count(),q)):
        if any(q&mask==q for q in valid):
            continue
        forbid=full^mask
        left_ok=lo&forbid==0
        right_ok=hi&forbid==0
        capacity=int(left_ok.sum()+right_ok.sum())
        if capacity<b:
            continue
        ld=[]
        rd=[]
        for i,(u,v) in enumerate(edges):
            if forbid>>i&1:
                both=left_ok[u]&right_ok[v]
                ld.append(u[both])
                rd.append(v[both])
        u,v=(np.concatenate(seq) if seq else np.empty(0,np.int32) for seq in [ld,rd])
        # Isolated vertices cost no matching time in the compressed graph.
        il,ii=np.unique(u,return_inverse=True)
        ir,jj=np.unique(v,return_inverse=True)
        a,c,k=independent(len(il),len(ir),ii,jj)
        upper=capacity-k
        count[mask]=[capacity,k]
        if upper<b:
            invalid.append(mask)
            continue
        left_ok[il[~a]]=False
        right_ok[ir[~c]]=False
        assert left_ok.sum()+right_ok.sum()==upper
        chosen=np.sort(np.r_[left[left_ok],right[right_ok]])[:b]
        table=P.copy()
        table[x//2:]=False
        table[chosen]=True
        seen=sum(1<<i for i,s in enumerate(nums)
                 if np.any(table[:s//2+1]&table[s:s-s//2-1:-1]))
        assert seen==mask and len(chosen)==b
        valid.append(mask)
        count[mask].append(addresses(chosen))
    values=[int(any(u&mask==u for u in valid)) for mask in range(full+1)]
    f=higher.infer(dict(ports=list(map(str,nums)),values=values))
    return dict(x=x,law=f,profile=higher.report(f),rivals=empty(f),checked=count,discarded=invalid)


def main():
    rows=[]
    facts=json.loads((HERE/'tables.json').read_text())
    for d,row in zip(facts,sources(),strict=True):
        a=solve(row)
        assert a['x']==d['x']
        print(a['x'],d['one']['lower']['rho'],a['profile']['rho'],d['two']['lower']['rho'],
              a['profile']['steps'],len(a['discarded']),flush=True)
        rows.append(a)
    raw=json.dumps(rows,sort_keys=True,separators=(',',':'))+'\n'
    dst=HERE/'matching.json'
    if '--check' in sys.argv:
        assert raw==dst.read_text()
    else:
        dst.write_text(raw)


if __name__=='__main__':
    main()
