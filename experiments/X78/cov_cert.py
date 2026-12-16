"""保留单端短标记的双端协方差证书，只依赖 Python 标准库。"""
from fractions import Fraction as F
from itertools import permutations
from pathlib import Path
from collections import defaultdict
from math import prod
import hashlib, json, sys, gzip
ROOT = Path(__file__).resolve().parent
WITNESS = ROOT/'cov_weights.json.gz'
DIGEST = ROOT/'cov_cert.json'
B = 132
D = 64
T = 51
S = B-2*D
A = F(127,100)
alpha = 1/A
beta = (1-alpha**2)/2
assert D*33<=16*B and 0<S<T<D<B//2 and alpha<1 and beta>0
def triples():
    for i in range(S,D):
        for j in range(i,D):
            for e in (1,2):
                k=B-e-i-j
                if j<=k<D: yield (i,j,k), e
def quads():
    for i in range(T,D):
        for j in range(B-D-i,T):
            for k in range(j,T):
                for e in (1,2,3):
                    l=B-e-i-j-k
                    if k<=l<T: yield (i,j,k,l), e

def maxprod(x,e):
    # Water filling on the shifted cube sum_i w_i=e.
    p=sorted(x)[e-1]
    f=F(e-sum(t<p for t in x),x.count(p))
    return F(prod(t+(1 if t<p else f if t==p else 0) for t in x),B**len(x))

def inspect(weights):
    n,g,q=[weights[key] for key in ('n','g','q')]
    v3=list(triples())
    v4=list(quads())
    assert len(n)==len(g)==len(v3) and len(q)==len(v4)
    assert all(type(t)==int and t>=0 for t in n+g+q)
    val=defaultdict(list)
    mults=[len(set(permutations(y))) for y,e in v3]
    normal=lambda a:F(6*B**2,sum(t*m for t,m in zip(a,mults)))
    an,ag=normal(n),normal(g)
    e2n=defaultdict(int)
    e2h=defaultdict(int)
    e3h=defaultdict(int)
    for ((y,e),m,b,c) in zip(v3,mults,n,g):
        mx=maxprod(y,e)
        val['tri_n_over_A'].append(mx*b*an/A)
        val['tri_h'].append(mx*c*ag)
        assert c*ag>=beta*b*an
        val['tri_shift'].append(mx*(c*ag-beta*b*an)/alpha)
        for i in y:
            for j,coeff in enumerate(((2,1,0),(0,1,2))[e-1]):
                e2n[i,j]+=m*b*coeff*B
                e2h[i,j]+=m*c*coeff*B
    for ((y,e),b) in zip(v4,q):
        i,j,k,l=y
        assert i+j>=B-D and T<=i<D and S<=j<=k<=l<T
        val['quad_h_over_alpha'].append(6*maxprod(y,e)*b*ag/alpha)
        orders=set(permutations((j,k,l)))
        for t,sign in zip(y,(-1,1,1,1)):
            for v,coef in enumerate(((1,0,0),(1,2,1),(0,0,1))[e-1]):
                e2h[t,v]+=6*sign*b*len(orders)*coef
        for a,b0,c0 in orders:
            if b0<=c0:e3h[b0,c0,e]+=b
    for (b,c,e),total in e3h.items():
        # max b c (1-b-c) on paired bins where the large point is unique
        assert B-b-c-2>c+1
        val['unbal_h_over_alpha'].append(F(6*(b+1)*(c+1)*(B-b-c-2)*total,B**4)*ag/alpha)
    for i in range(S,D):
        mid=F(2*i+1,2*B)
        w=1/mid+1/(1-mid)
        slope=1/(1-mid)**2-1/mid**2
        for j in range(3):
            tangent=w+F(j-1,2*B)*slope
            assert tangent>0
            a=F(e2n[i,j],12*B**2)*an/tangent
            h=F(e2h[i,j],12*B**2)*ag/tangent
            assert a>=0 and h>=beta*a,(i,j,float(a),float(h))
            val['semi_n_over_A'].append(a/A)
            val['semi_h'].append(h)
            val['semi_h_support'].append((h-beta*a)/alpha)

    result={}
    for key,arr in val.items():
        v=max(arr)
        assert v<1,(key,v,float(v))
        result[key]=int(v*10**9+1)/10**9
    return dict(grid=B,cut=D,t=T,triples=len(v3),quads=len(v4),
        n_scale=str(an),h_scale=str(ag),checks_upper=result,
        data_sha256=hashlib.sha256(WITNESS.read_bytes()).hexdigest())
if __name__=='__main__':
    if not __debug__:raise SystemExit("请在默认 Python 模式复核")
    out=inspect(json.loads(gzip.decompress(WITNESS.read_bytes())))
    if '--verify' in sys.argv:
        assert out==json.loads(DIGEST.read_text())
    else:DIGEST.write_text(json.dumps(out,indent=2)+'\n')
    print(json.dumps(out,indent=2))
