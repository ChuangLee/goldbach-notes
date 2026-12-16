#!/usr/bin/env python3
"""Exact integer test for the projected model. The certificate checker uses only the standard library."""
from collections import Counter
from fractions import Fraction
from functools import lru_cache
from itertools import combinations
from math import factorial, prod, gcd, lcm
from pathlib import Path
import json,sys
def parts(n,k,low=1):
    if k==1:
        if n>=low: yield n,
        return
    for i in range(low,n//k+1):
        for q in parts(n-i,k-1,i): yield (i,)+q

def build(b,uniform=0):
    assert b%2==1
    rows=[(b,)]+list(parts(b,2))+list(parts(b,3))+[q for q in parts(b,4) if 2*q[-1]<b]
    C=[t for t in rows if len(t)==3 and 2*t[-1]<b]
    Q=[t for t in rows if len(t)==4]
    n,m=len(C),len(Q)
    base=C+Q
    V={r:Counter() for r in rows}
    for i,t in enumerate(base):
        V[t][i]+=1
        for a in t:V[(a,b-a)][i]-=1
        if i<n:V[(b,)][i]+=2
        else:
            for a,c in combinations(t,2):
                if 2*(a+c)<b:
                    V[(a,c,b-a-c)][i]-=1
                    V[(a,b-a)][i]+=1
                    V[(c,b-c)][i]+=1
    def clean(v):
        return {i:w for i,w in v.items() if w}
    V={a:clean(v) for a,v in V.items()}
    marks={}
    for r,v in V.items():
        for k in range(len(r)):
            for q in combinations(r,k):
                marks.setdefault(q,Counter()).update(v)
    marks={q:clean(v) for q,v in marks.items() if clean(v)}
    assert all(2*sum(q)>b for q in marks)
    n0=n*(n+1)//2
    def index(i,j):
        if i<j:i,j=j,i
        if j>=n:return None
        if i>=n:return n0+(i-n)*n+j
        return j*n-j*(j+1)//2+i
    def pair(v,w):
        a=Counter()
        for i,k in v.items():
            for j,l in w.items():
                h=index(i,j)
                if h is not None:a[h]+=k*l
        return clean(a)
    @lru_cache(None)
    def direct(q,y):
        x=sum(q);h=x+y-b
        if 14*(x+y)+5*max(x,y)<17*b or 13*max(x,y)<7*b:return True
        for j in range(1,len(q)):
            for v in combinations(q,j):
                d=sum(v)
                if h<d<4*b-5*x-2*y and 2*x+3*y<3*b:return True
                if any(2*k*h<y and d>2*h and (k-1)*(d-2*h)>2*y-b and d<x-(2*k-1)*h
                       for k in range(2,6)):return True
        return False
    def ok(q,s):
        return direct(q,sum(s)) or direct(s,sum(q))
    def free(t,y):
        return 1000*y<uniform*b or 15*y<8*b or any(
            (3*y+r<2*b and 5*y-2*r<2*b and 7*y<4*b) or
            (9*y-2*r<4*b and 13*y+2*r<8*b and 3*y<4*r and 5*y-2*r<2*b)
            for r in t)
    @lru_cache(None)
    def D2(a,c):
        # A retained prime a, plus two complementary slots, the smaller of length c.
        v=Counter()
        for i,t in enumerate(base):
            for j,p in enumerate(t):
                if a!=p:continue
                u=t[:j]+t[j+1:]
                v[i]+=sum(sum(z)==c for s in range(1,len(u)) for z in combinations(u,s))
        return clean(v)
    F={q:Counter({i:1}) for i,q in enumerate(C)}
    for j,q in enumerate(Q):
        for a,c in combinations(q,2):
            if 2*(a+c)>b:F[tuple(sorted((a,c,b-a-c)))][j+n]+=1
    E=[[],[],[],[],[],[]]
    marks_sorted=sorted(marks)
    for i,s in enumerate(marks_sorted):
        y=sum(s)
        for v in marks_sorted[:i+1]:
            if ok(v,s):E[0].append(pair(marks[s],marks[v]))
        for t in C:
            a,c,r=t
            if 2*a+3*y<2*b:
                E[1 if ok((a,c),s) else 2].append(pair(marks[s],D2(a,c)))
            if free(t,y):
                overlap=ok((a,c),s) or 2*a+3*y<2*b
                E[4 if overlap else 5].append(pair(marks[s],F[t]))
        if len(s)==2:
            for t in Q:
                if 2*sum(t[:2])+3*y<2*b:E[3].append(pair(marks[s],V[t]))
    def inequalities():
        mass={t:Fraction(b,prod(t)*prod(factorial(k) for k in Counter(t).values())) for t in rows}
        for i,s in enumerate(rows):
            for t in rows[:i+1]:
                if len(s)+len(t)<=7:yield s,t,pair(V[s],V[t]),mass[s]*mass[t]
    return n0,n0+n*m,E,inequalities

def echelon(E,keep=None):
    piv={}
    for group in E:
        for row in sorted(group,key=len):
            r=row.copy() if keep is None else {k:v for k,v in row.items() if k in keep}
            while r:
                k=max(r)
                if k not in piv:
                    piv[k]=r
                    break
                a=piv[k];s=r[k];t=a[k]
                g=gcd(s,t);s//=g;t//=g
                if t!=1:r={i:v*t for i,v in r.items()}
                for i,v in a.items():
                    r[i]=r.get(i,0)-s*v
                    if not r[i]:del r[i]
                if r and abs(t)>1:
                    f=gcd(*r.values())
                    if f>1:r={i:v//f for i,v in r.items()}
        yield piv

def dot(a,x):
    return sum(v*x[i] for i,v in a.items())

def lp(n0,size,E,inequalities,signed=True,cap=True):
    import numpy as np
    from scipy.sparse import csr_matrix,vstack
    from scipy.optimize import linprog
    def mat(rows):
        ind=[0];val=[];cols=[]
        for r in rows:
            val.extend(r.values());cols.extend(r.keys());ind.append(len(cols))
        return csr_matrix((np.array(val,dtype=float),cols,ind),shape=(len(ind)-1,size))
    eq=mat(r for group in E for r in group)
    ineq=iter(inequalities())
    _,_,o,_=next(ineq);obj=np.zeros(size)
    for i,k in o.items():obj[i]=k
    masses=[];rows=[]
    for _,_,v,m in ineq:
        if v:rows.append(v);masses.append(float(m))
    a=mat(rows)
    if cap:
        a=vstack([a,-a],format='csr')
        masses*=2
    bounds=([(None,0)]*n0+[(0,None)]*(size-n0)) if signed else (None,None)
    res=linprog(obj,A_ub=-a,b_ub=masses,A_eq=eq,b_eq=np.zeros(eq.shape[0]),bounds=bounds,method='highs-ipm')
    assert res.success,res.message
    return res

def make(b,noise=10**-10):
    n0,size,E,inequalities=build(b)
    sol=lp(n0,size,E,inequalities).x
    assert len(sol)==size
    keep={i for i,z in enumerate(sol) if abs(z)>noise}
    for piv in echelon(E,keep):pass
    z=[Fraction(round(float(v)*10**13)) if i in keep else Fraction(0) for i,v in enumerate(sol)]
    for i,r in sorted(piv.items()):
        z[i]=Fraction(0)
        z[i]=-dot(r,z)/r[i]
    scale=lcm(*(v.denominator for v in z))
    x=[int(v*scale) for v in z]
    return {'grid':b,'vector':[[i,v] for i,v in enumerate(x) if v]}

def verify(data,rank=False):
    b=data['grid']
    n0,size,E,ineq=build(b)
    x=[0]*size
    for i,v in data['vector']:
        assert isinstance(v,int) and (v<0 if i<n0 else v>0)
        x[i]=v
    for group in E:
        assert all(dot(r,x)==0 for r in group)
    den=None; maximum=Fraction(0);num=0
    for s,t,a,m in ineq():
        num+=1
        if len(s)==len(t)==1:
            den=-dot(a,x)
            assert den>0 and m==1
        else:
            maximum=max(maximum,abs(dot(a,x))/(den*m))
    assert maximum<1
    ans={'grid':b,'denominator':den,'nonzero':sum(v!=0 for v in x),'variables':size,
         'groups':[len(g) for g in E],'positive_checks':num,
         'largest_non_target_absolute_density_e9':-(-maximum*10**9//1),'g':0}
    if rank:ans['ranks']=[len(piv) for piv in echelon(E)]
    return ans

if __name__=='__main__':
    if '--probe' in sys.argv:
        for arg in sys.argv[2:]:
            fields=arg.split(':');b=int(fields[0]);uniform=int(fields[1]) if len(fields)>1 else 0
            n0,size,E,ineq=build(b,uniform)
            for k in (1,2,3,4,5,6):
                value=lp(n0,size,E[:k],ineq,signed=False,cap=False)
                print('grid',b,'uniform_per_mille',uniform,'groups',k,'relaxed_g',1+value.fun,flush=True)
        sys.exit()
    if '--make' in sys.argv:
        vals=[make(int(b)) for b in sys.argv[2:]]
        Path('four93.weights.json').write_text(json.dumps(vals,separators=(',',':'))+'\n')
    else:vals=json.loads(Path(__file__).with_suffix('.weights.json').read_text())
    print(json.dumps([verify(x,rank=True) for x in vals],indent=2))
