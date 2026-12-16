"""Exact Bernstein verification for truncated signed cycle mixtures.

Usage: python3 -B cap_eta.py [eta] [first_layer] [last_layer]
Needs chart/solve/determinant/mul/split from X98/cycle93.py.
"""
import sys
from pathlib import Path
from collections import defaultdict
from fractions import Fraction as F
from math import comb, factorial, lcm, prod
import json
from functools import lru_cache
from itertools import combinations

for root in (Path(__file__).resolve().parent, Path(__file__).resolve().parent.parent/'X98',
             Path.cwd()/'experiments/X98'):
    if (root/'cycle93.py').is_file():
        sys.path.insert(0,str(root))
        break
from cycle93 import chart, determinant, split, add, mul, signed_peak, examples

CERTIFIED = [0,0,0,0,722920,-18172908,139632378,-603794453,1331042202]

def adjust(A,e):
    aa=list(A)
    out=list(A)
    for j in range(1,5):
        aa=[aa[n+1]*n*(n+1)*e/j if n<8 else F(0) for n in range(9)]
        out=[x+y for x,y in zip(aa,out)]
    z=lcm(*(a.denominator for a in out[4:]))
    return [0]*4+[int(a*z) for a in out[4:]]

@lru_cache(None)
def multinomial_denominator(k,t):
    return prod(factorial((t>>(4*j))&15) for j in range(k))

def approximate(V,D,A,e,k):
    N=len(A)-1
    if any(max(v[i] for v in V) <=e for i in range(k)):return F(0),F(0)
    B=lcm(D.denominator,e.denominator,*(v.denominator for row in V for v in row))
    X=[tuple(int(B*v[i]) for v in V) for i in range(k)]
    one=(B,)*k
    qD,qe=int(B*D),int(B*e)
    active={}
    eps={}
    for i in range(k):
        lo,hi=max(min(X[i]),qe),max(X[i])
        assert hi<=qD or lo>=qD
        for j in range(1,N-k+2):
            active[i,j]=[]
            err=F(0)
            if j==1:
                if hi<=qD:active[i,j].append((0,1))
                continue
            for r in range(j+1):
                q=r*qD+(j-r)*qe
                if q>=hi: continue
                sign=(-1)**r*comb(j,r)
                if q>lo:
                    # Error of dropping the truncated monomial, or using the
                    # ordinary polynomial all the way to the low endpoint.
                    plus=hi*(hi-q)**(j-1)
                    minus=lo*(q-lo)**(j-1)
                    # q/j is rational. The exact critical value is needed.
                    if lo*j<=q:minus=F(q**j*(j-1)**(j-1),j**j)
                    chosen=min(plus,minus)
                    err+=abs(sign)*F(chosen,B**j)
                    if plus<=minus:continue
                active[i,j].append((q,sign))
            if err:eps[i,j]=err

    # Nominal ordinary polynomials for any set of retained factors.
    # Strip prod X_i during the recurrence to keep degrees lower.
    @lru_cache(None)
    def nominal(mask):
        if not mask:return {0:{0:1}}
        bit=mask&-mask
        i=bit.bit_length()-1
        prev=nominal(mask^bit)
        out=defaultdict(lambda:defaultdict(int))
        for b,P in prev.items():
            for j in range(1,min(N-k+1,N-(k-mask.bit_count())-b)+1):
                for q,sign in active[i,j]:
                    R=P
                    if j>1:
                        lin=tuple(v-q for v in X[i])
                        for _ in range(j-1):R=mul(R,lin)
                    add(out[b+j],R,sign*comb(b+j,j))
        return out

    @lru_cache(None)
    def norm(fixed,offset):
        keep=((1<<k)-1)^fixed
        degree=N-offset
        acc=defaultdict(int)
        for n,P in nominal(keep).items():
            if n>degree or not A[n+offset]:continue
            R=P
            for _ in range(degree-n):R=mul(R,one)
            add(acc,R,A[n+offset]*comb(n+offset,offset))
        for i in range(k):
            if keep>>i&1:acc=mul(acc,X[i])
        top=max((abs(z)*multinomial_denominator(k,t) for t,z in acc.items()),default=0)
        return F(top,B**degree*factorial(degree))
    weights={(0,0):F(1)}
    for (i,j),epsij in eps.items():
        for (M,q),z in list(weights.items()):
            T=M|(1<<i)
            if T!=M and q+j+k-T.bit_count()<=N:
                weights[T,q+j]=weights.get((T,q+j),F(0))+z*epsij*comb(q+j,j)
    top=norm(0,0)
    err=sum(value*norm(*key) for key,value in weights.items() if key!=(0,0))
    nominal.cache_clear()
    norm.cache_clear()
    return top,err


def verify(e,first=2,last=8,R=F(9999,10000),coeff=None):
    D,A=examples[1]
    assert __debug__
    A=(CERTIFIED if e==F(1,20) else adjust(A,e)) if coeff is None else coeff
    peak=signed_peak(D,A,e)
    assert peak>0
    answer=[]
    for k in range(first,last+1):
        cells=visits=depth=0
        vol=F(0)
        top=F(0)
        def walk(V,d):
            nonlocal visits,depth,top
            visits+=1
            f,err=approximate(V,D,A,e,k)
            if (f+err)<=R*peak:
                top=max(top,(f+err)/peak)
                depth=max(depth,d)
                return
            if d>=56 or visits>4000:
                print("failure",k,visits,d,float(f/peak),float(err/peak),V)
                raise ArithmeticError
            for C in split(V):walk(C,d+1)
        for m in range(4):
            for V in chart(k,D,m):
                vol+=abs(determinant(V));cells+=1
                walk(V,0)
        assert vol==F(1,factorial(k))
        row=dict(k=k,cells=cells,visited=visits,depth=depth,
                 upper_ceil_1e9=-(-top*10**9//1))
        print(row,file=sys.stderr,flush=True)
        answer.append(row)
    return dict(eta=str(e),D=str(D),coeff=A,peak=str(peak),cap=str(R),bounds=answer)

if __name__=='__main__':
    e=F(sys.argv[1]) if len(sys.argv)>1 else F(1,20)
    first=int(sys.argv[2]) if len(sys.argv)>2 else 2
    last=int(sys.argv[3]) if len(sys.argv)>3 else 8
    print(json.dumps(verify(e,first,last),indent=2))
