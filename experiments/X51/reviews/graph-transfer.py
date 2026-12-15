"""Small exact checks of GCD stars. All cases, thresholds and synthetic worlds are recorded."""
from math import log,isqrt,ceil,cos,acos,factorial,comb,prod
from itertools import combinations
from collections import Counter
from fractions import Fraction as F
from pathlib import Path
import sys,json

def product(a,b):
    c=[F(0)]*(len(a)+len(b)-1)
    for j,u in enumerate(a):
        for k,v in enumerate(b):
            c[j+k]+=u*v
    return c

def value(f,x):
    t=F(0)
    for c in reversed(f):t=t*x+c
    return t

def detector(lam,m):
    s=[sum(F(lam**i,factorial(i))for i in range(k+1))for k in range(m+1)]
    q=[F(0)]*(m+1)
    c=[F(1)]
    for i in range(m+1):
        for j,t in enumerate(c):q[j]+=(-1)**i*t*s[m-i]/s[m]
        c=product(c,[F(-i,i+1),F(1,i+1)])
    p=product(q,q)
    coeff=[sum((-1)**(j-i)*comb(j,i)*value(p,i)for i in range(j+1))for j in range(len(p))]
    assert p[0]==1 and all(abs(v)<=5**i for i,v in enumerate(coeff))
    return p,coeff

def evaluate(poly,vals,den=1):
    return sum(t*sum(v**j for v in vals)/den**j for j,t in enumerate(poly))

def data(N):
    P=bytearray([1])*(N+1)
    P[:2]=bytes(2)
    for p in range(2,isqrt(N)+1):
        if P[p]:P[p*p::p]=bytes((N-p*p)//p+1)
    qmax=isqrt(3*N//4)
    small=[p for p in range(2,qmax+1) if P[p]]
    rows=[]
    for p in range(N//4+1,N//3+1):
        if not P[p]:continue
        n=N-p
        f=[]
        z=n
        for q in small:
            if q*q>z:break
            if z%q==0:
                f.append(q)
                while z%q==0:z//=q
        if z>1:f.append(z)
        assert all(P[q]for q in f)
        rows.append((p,n,bool(P[n]),f))
    return rows,qmax,len(small)

def raw_graph(N,rows,r):
    M=len(rows)
    G=sum(v for p,n,v,f in rows)
    bit={}
    for i,(_,_,_,f) in enumerate(rows):
        for q in f:bit[q]=bit.get(q,0)|(1<<i)
    degrees=[]
    for i,(_,_,prime,f) in enumerate(rows):
        neighbors=0
        for q in f:neighbors|=bit[q]
        d=bin(neighbors).count('1')-1
        if prime:assert d==0
        degrees.append(d)
    cw=sum(F(1,1+d)for d in degrees)
    assert G<=degrees.count(0)<=cw<=G+r
    filters=[]
    for k in [2,4,8,16,32,64,128]:
        t=k+1
        val=sum(1 if d==0 else (1-cos(t*acos(1-2*d/M)))*M/(2*t*t*d)for d in degrees)
        err=r*(1+M/(t*t))
        assert G-1e-6<=val<=G+err+1e-6
        filters.append([k,round(val,8),round(err,8),round(val-err,8)])
    return dict(N=N,M=M,G=G,isolated=degrees.count(0),cw=round(float(cw),8),
                clique_bound=r,degree_hist=sorted(Counter(degrees).items()),fejer=filters)

def weighted(rows,R,lam,m):
    f=Counter(q for p,n,prime,qs in rows for q in qs if q<=R)
    D=[sum(q<=R for q in qs)for p,n,prime,qs in rows]
    M=len(rows)
    a=[sum((q-1)*(f[q]-1) for q in qs if q<=R)for p,n,prime,qs in rows]
    P,C=detector(lam,m)
    I=evaluate(P,D)
    B=evaluate(P,a,M)
    assert I==sum(sum(comb(j,k)*C[k]for k in range(min(len(C),j+1)))for j in D)
    assert I>=D.count(0) and B>=a.count(0)
    return dict(R=R,lam=lam,m=m,rough=D.count(0),no_neighbor=a.count(0),
                D_hist=sorted(Counter(D).items()),
                D_square=round(float(I),9),star_square=round(float(B),9),
                mean_abs_shift=round(sum(abs(x*M-y)for x,y in zip(D,a))/M**2,9),
                sums=[sum(x**j for x in a)for j in range(len(P))])

def split(rows,R,lam,m):
    P,C=detector(lam,m)
    short=[F(0),F(0)]
    totals=[F(0),F(0)]
    for _,n,prime,f in rows:
        for j,qmax in enumerate([R,2*R]):
            use=[q for q in f if q<=qmax]
            totals[j]+=value(P,len(use))
            for k in range(min(len(C),len(use)+1)):
                short[j]+=C[k]*sum(prod(B)<=2*R for B in combinations(use,k))
    cnt=sum(R<q<=2*R for p,n,pr,f in rows for q in f)
    gap=(1-value(P,1))*cnt
    assert short[0]-short[1]==gap
    long=[a-b for a,b in zip(totals,short)]
    def conv(t):return [round(float(x),8)for x in t]
    return dict(R=R,m=m,lam=lam,hits=cnt,short=conv(short),long=conv(long),
                total=conv(totals),difference=conv([gap,long[0]-long[1],totals[0]-totals[1]]))

def probe(N):
    rows,R,r=data(N)
    lam=ceil(log(log(N)))
    return dict(graph=raw_graph(N,rows,r),
            finite=[weighted(rows,R,lam,m)for m in (2,4,6,8)],
            shift=split(rows,isqrt(N)//4,lam,6))

def pair(lam,chosen):
    # Barycentric interpolation at 0. Chosen supports came from a separate low-size search.
    pts=[0]+chosen
    k=len(pts)-2
    diff=[prod(F(y,y-x)for y in pts[1:]if x!=y) for x in pts]
    diff[0]=-1
    assert all(abs(t)<=F(lam**x,factorial(x)) for x,t in zip(pts,diff))
    assert all(sum(t*x**a for t,x in zip(diff,pts))==0 for a in range(k+1))
    assert sum(t*x**(k+1)for t,x in zip(diff,pts))!=0
    return dict(lam=lam,k=k,support=pts,difference=list(map(str,diff)),
                positive_zero=0,negative_zero=1,
                max_fraction_nonzero=round(max(float(abs(v)*factorial(x)/lam**x) for v,x in zip(diff,pts)if x),9))

def main():
    d=dict(scope='实窗用全部补数，非平方自由行也在内。试验截止取 floor(sqrt(3N/4))，λ=ceil(log log N)。这是有限样本压力测试，渐近参数另见正文。二项式与阶乘点积、切分差和合成样本用有理数复核。',
            fields=dict(fejer=['degree','upper','charge','lower'],sums='第 j 项除以 M^j 即加权度 j 次幂和。',difference='short(R)−short(2R)，long(R)−long(2R)，总差。'),
            real=[probe(N)for N in (262144,1048578)],
            synthetic=[pair(8,[1,2,3,4,9,10,11,13,14,17,19,22,26]),
              pair(20,[1,2,3,4,5,7,9,10,13,15,16,17,18,20,23,24,25,27,28,30,33,35,36,38,40,42,45,48,50,52,55,58,61,65,70])])
    output=Path(__file__).with_suffix('.json')
    if '--emit' in sys.argv:output.write_text(json.dumps(d,ensure_ascii=False,sort_keys=True,indent=2)+'\n')
    if '--check' in sys.argv:
        def compare(a,b):
            if isinstance(a,(tuple,list)):
                assert len(a)==len(b)
                for x,y in zip(a,b):compare(x,y)
            elif isinstance(a,dict):
                assert a.keys()==b.keys()
                for k in a:compare(a[k],b[k])
            elif isinstance(a,float):assert abs(a-b)<2e-7
            else:assert a==b
        compare(d,json.loads(output.read_bytes()))
    for r in d['real']:
        print({k:v for k,v in r['graph'].items()if k!='degree_hist'})
        for a in r['finite']:print({k:v for k,v in a.items()if k not in ('sums','D_hist')})
        print(r['shift'])
    for a in d['synthetic']:print(a['lam'],a['k'],a['max_fraction_nonzero'])

if __name__=='__main__':main()

