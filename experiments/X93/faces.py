"""Closed families of visible true prime slots and exact inversion of moving small pieces.
No dependencies beyond the Python 3.9 standard library and the accompanying graph/residue.
"""
from collections import Counter, defaultdict
from functools import lru_cache
from itertools import product
from math import prod
from graph import edges
from residue import rows,mask
import json
# slots left (a,s,r) -> bits (1,2,4); right similarly at bits (8,16,32)
tag={'A':3,'B':5,'C':1,'U':0}
sub=lambda u: (v for v in range(64) if v&u==v)
pc=lambda n: bin(n).count('1')
def body(m):
    return frozenset(v for e in m for v in sub(tag[e[0]]+8*tag[e[1]]))
singles=frozenset(v for v in range(64) if pc(v)<=1)
cross=frozenset(v for v in range(64) if pc(v&7)<=1 and pc(v>>3)<=1)
def value(K,t):
    return sum((-1)**pc(v) for v in K if v&t==v)
def poly(E):
    return {s:sum((-1)**(pc(t)+pc(s)) for t in E if s&t==s) for s in E}
@lru_cache(None)
def audit(m):
    K=body(m)
    if not K:return 0,0,0,(),()
    # Truncated expansion in split indicators
    gaps=tuple(t for t in range(64) if t not in K and all(s in K for s in sub(t) if s!=t))
    for t in gaps:
        assert value(K,t)==(-1)**(1+pc(t))
    for E in (singles,cross,K):
        if not E<=K:continue
        c=poly(E)
        for t in range(64):
            assert sum(z for s,z in c.items() if not s&t)==value(E,t)
        assert all(value(E,t)==int(t==0) for t in E)
    assert 6 not in K and 48 not in K
    return 1,int(singles<=K),int(cross<=K),gaps,tuple(sorted(K))
def trial(n):
    ts=[t for t in rows(n,3) if t[0]<t[1]<t[2] and 2*t[2]<n]
    d={}
    for mode,name in enumerate(('noU','U8/15','Ucreative','Uall')):
        masks=Counter(mask(t,w,mode) for t,w in product(ts,repeat=2))
        a,b,c=[sum(v*audit(m)[i] for m,v in masks.items()) for i in range(3)]
        # A true cross between two large or two middle slots can only arise
        # from a compatible double-double edge. All four such edges suffice.
        for m in masks:
            assert audit(m)[2]==int(all(e in m for e in ('AA','AB','BA','BB')))
        d[name]={'any':a,'43_34':b,'43_34_44':c}
    return dict(n=n,triples=len(ts),pairs=len(ts)**2,modes=d)
def example(t,w):
    m=mask(t,w,2)
    a,b,c,g,K=audit(m)
    return dict(t=t,w=w,hosts=m,faces=K,missing=g,cancel_single=bool(b),cancel_joint=bool(c))
# A_i, A_ij and A_ii data have overlapping support. The latter are one and
# the same function by construction. Inversion works for arbitrary signs.
unit=((1,0),(0,1),(0,0))
def shift(src,p):
    return {(x-p[0],y-p[1]):v for (x,y),v in src.items()}
def add(*items):
    ret=defaultdict(int)
    for sign,src in items:
        for k,v in src.items():ret[k]+=sign*v
    return {k:v for k,v in ret.items() if v}
def move(d,j):return (d*unit[j][0],d*unit[j][1])
def vadd(p,q):return (p[0]+q[0],p[1]+q[1])
def vsub(p,q):return (p[0]-q[0],p[1]-q[1])
def undifference(src,v):
    # Exact geometric summation on each lattice line. Only the observed
    # difference is used. Its total on each complete line has to vanish.
    j=0 if v[0] else 1
    assert v[j]>0
    lines=defaultdict(dict)
    for p,a in src.items():
        i=p[j]//v[j]
        lines[vsub(p,(i*v[0],i*v[1]))][i]=a
    out={}
    for p,col in lines.items():
        value=0
        for i in range(max(col),min(col)-1,-1):
            value+=col.get(i,0)
            if value:out[vadd(p,(i*v[0],i*v[1]))]=value
        assert value==0
    return out
def test_inverse(d,n=200,h=2):
    starts=[1+6*i for i in range(d)]
    seq=list(product(range(3),repeat=d))
    bases={tuple(sorted(set(j))) for j in seq}
    controls={}
    for t in bases:
        controls[t]={(x,y):((3*x+7*y+sum(5**i for i in t)+x*y)%11)-5
                     for x in range(56,67) for y in range(56,67) if n-x-y>55}
        controls[t]=add((1,controls[t]))
    Y={}
    for ks in seq:
        Y[ks]=add(*[(1,shift(controls[tuple(sorted(set(j)))],
                          tuple(sum((s+h*k)*unit[i][z] for i,s,k in zip(j,starts,ks)) for z in range(2))))
                     for j in seq])
    for js in seq:
        # Step 1. Eliminate the two nonselected slots per small piece.
        Q=Y
        for k,j in enumerate(js):
            l,m=sorted(set(range(3))-{j})
            Q={tail:add((1,Q[(2,)+tail]),(-1,shift(Q[(1,)+tail],move(h,l))),
                        (-1,shift(Q[(1,)+tail],move(h,m))),
                        (1,shift(Q[(0,)+tail],vadd(move(h,l),move(h,m)))))
               for tail in product(range(3),repeat=d-k-1)}
        # Step 2. Write each T_j-T_l as sign * translation * (1-T_v).
        a=(0,0);vs=[];sign=1
        for j,s in zip(js,starts):
            a=vadd(a,move(s,j))
            for l in sorted(set(range(3))-{j}):
                u,v=move(h,j),move(h,l)
                if u<v:base=u;delta=vsub(v,u)
                else:base=v;delta=vsub(u,v);sign*=-1
                a=vadd(a,base);vs.append(delta)
        Q=add((sign,shift(Q[()],(-a[0],-a[1]))))
        for v in vs: Q=undifference(Q,v)
        assert Q==controls[tuple(sorted(set(js)))]
    return {'d':d,'input_positions':len(seq),'output_assignments':len(seq),
            'distinct_slot_sets':len(controls),'input_nonzero':sum(map(len,Y.values()))}
if __name__=='__main__':
    t=(15,492,493);s=(60,445,495);u=(20,485,495)
    print(json.dumps(dict(grids=[trial(n) for n in (31,45,71,101)],
        examples=[example(t,t),example(s,u),example(s,s)],
        inverse=[test_inverse(i) for i in (1,2,3)]),indent=2))
