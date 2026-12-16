"""Exact common linear witnesses on a simplex lattice, integers only.
On a shape q, count all ordered partitions into 3 prescribed slots. A and B
mark two singletons, C marks just the first, U frees them all. Lattice spacing
is 1/N. The short kernel is supported below the smallest positive lattice size.
"""
from collections import Counter, defaultdict
from itertools import combinations, product
from math import factorial,prod
import json
from pathlib import Path
from graph import edges
def rows(n,k,a=1):
    if k==1:
        if n>=a: yield (n,)
        return
    for u in range(a,n//k+1):
        for z in rows(n-u,k-1,u):
            yield (u,*z)
def mult(t):
    return factorial(len(t))//prod(factorial(c) for c in Counter(t).values())
def coarse(q):
    if len(q)==3:
        if q[0]<q[1]<q[2]:yield q,(1,1,1,1)
        return
    assert len(q)==4
    for i,j in combinations(range(4),2):
        t=tuple(sorted([q[i]+q[j]]+[q[l] for l in range(4) if l!=i and l!=j]))
        if not t[0]<t[1]<t[2]:continue
        yield t,((0,0,0,1),(0,1,1,1),(1,0,1,1))[t.index(q[i]+q[j])]
def witness(n,h):
    # Weight 1 for each ordered triple of sum n. For a 4-piece use one
    # prescribed small h and any ordered triple of sum n-h with all entries >h.
    D=defaultdict(Counter)
    for k in (3,4):
        for v in rows(n-(k-3)*h,3,1 if k==3 else h+1):
            q=v if k==3 else (h,)+v
            residue=tuple(sorted(x%h for x in v))
            for t,b in coarse(q):
                if 2*h>=t[0] or 2*t[-1]>=n:continue
                key=(t,residue)
                for x,a in zip('ABCU',b):D[key][x]+=(-1)**(k-3)*mult(v)*a
    assert all(r==tuple(sorted(x%h for x in t)) for t,r in D)
    assert all([c[x] for x in 'ABCU']==[0,0,-6,-12] for c in D.values())
    return {'n':n,'h':h,'cells':len(D),'residues':len(set(r for _,r in D)), 'Lx6':[0,0,-6,-12]}
def allowU(t,y,mode):
    n=sum(t)
    a,s,r=t
    if mode==0:return False
    if mode==3 or 15*y<8*n:return True
    if mode==1:return False
    def L(u):return 3*y+u<2*n and 5*y-2*u<2*n and 7*y<4*n
    def S(u):return 9*y-2*u<4*n and 13*y+2*u<8*n and 3*y<4*u and 5*y-2*u<2*n
    return L(r) or L(s) or S(r)
def mask(t,w,mode):
    E=set(edges(t,w))
    for j,x in zip('AB',w[1:]):
        if allowU(t,w[0]+x,mode):E.add('U'+j)
    for i,y in zip('AB',t[1:]):
        if allowU(w,t[0]+y,mode):E.add(i+'U')
    return tuple(sorted(E))
R=((1,1,1,1),(1,0,1,1),(0,1,1,1),(0,0,0,1))
def certificate(n):
    ts=[t for t in rows(n,3) if t[0]<t[1]<t[2] and 2*t[2]<n]
    def potential(x):return R[0][x]-R[1][x]-R[2][x]
    def possible(E):
        # Equal signed total on the left and right of each component.
        q={i:{i} for i in range(8)}
        for e in E:
            x='ABCU'.index(e[0]);y='ABCU'.index(e[1])
            assert not potential(x)*potential(y)
            g=q[x]|q[4+y]
            for z in g:q[z]=g
        d=(1,1,-1,0,-1,-1,1,0)
        return all(sum(d[y] for y in q[x])==0 for x in q)
    out={}
    for mode,name in enumerate(('noU','U8/15','Ucreative','Uall')):
        mm=Counter(mask(t,w,mode) for t,w in product(ts,repeat=2))
        out[name]=dict(masks=len(mm),any=sum(v for m,v in mm.items() if m),
                       one_side_both=sum(v for m,v in mm.items() if possible(m)),both_sides_joint=0)
    return {'n':n,'triples':len(ts),'pairs':len(ts)**2,'modes':out}
def check_cross():
    W=((3,3,-2),(3,3,-2),(-2,-2,0))
    S=[[sum(x*y*W[i][j] for i,x in enumerate(r[:3]) for j,y in enumerate(t[:3])) for t in R] for r in R]
    assert S==[[4,0,0,0],[0,-1,-1,0],[0,-1,-1,0],[0,0,0,0]]
    return dict(Wtimes4=W,Ztimes4=S)
if __name__=='__main__':
    result={'grids':[certificate(n) for n in (31,45,71)],'minimax':check_cross(),
            'residue':[witness(n,h) for n in (31,71,113) for h in (1,2,3,4) if 3*(2*h+2)<n]}
    print(json.dumps(result,indent=2))
