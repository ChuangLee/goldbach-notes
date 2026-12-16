"""[B] X80 KTH/BOXLOW 小窗递推、合并除数权及真实素数盒。只用标准库。"""
from fractions import Fraction
from itertools import product, combinations
from collections import Counter
from functools import lru_cache
from math import fsum, log, exp, sqrt, prod, isqrt
from pathlib import Path
from hashlib import sha256
import sys, json

ROOT=Path(__file__).resolve().parent

def factors(n):
    vals=[]
    p=2
    while p*p<=n:
        while n%p==0:
            vals.append(p)
            n//=p
        p+=1+(p>2)
    return tuple(vals+[n] if n>1 else vals)

def first_primes(maximum):
    s=bytearray([1])*(maximum+1)
    s[:2]=bytes(2)
    for i in range(2,isqrt(maximum)+1):
        if s[i]:s[i*i::i]=bytes((maximum-i*i)//i+1)
    return [i for i,v in enumerate(s) if v]

def prime_boxes(N=10**15, power=10**10):
    # 整数单独判素。每盒只选三枚，所有有序配对取齐。
    L=log(N)
    primes=first_primes(10**6)
    def isprime(n):
        assert 2<=n<=10**12
        for p in primes:
            if p*p>n:break
            if n%p==0:return False
        return True
    def box(mid,w):
        n=round(mid)
        ret=[]
        while n<=mid*exp(w):
            if isprime(n):ret.append(n)
            if len(ret)==3:return ret
            n+=1
        raise AssertionError((mid,w,ret))
    def f(d):
        if d>power:return 0
        if d==1:return 1
        return (int.from_bytes(sha256(str(d).encode()).digest()[:4],"big")%211)-105
    multiplicity=Counter()
    def row(xs):
        assert len(xs)==len(set(xs))
        n=prod(xs)
        assert 3*N<=8*n and 16*n<=13*N and n>power
        multiplicity[n]+=1
        return sum(f(prod(u)) for k in range(len(xs)+1) for u in combinations(xs,k))
    def mean(vals):
        vals=list(vals)
        return Fraction(sum(vals),len(vals))
    def mean_rows(*sets):
        return mean(row(xs) for xs in product(*sets) if len(set(xs))==len(xs))
    c0=.5
    m=19
    center=sqrt(c0*N)
    step=log(power/center)/(m+.5)
    J={i:box(center*exp(i*step),step/20) for i in range(-m,m+2)}
    assert max(J[m])<power<min(J[m+1])
    assert all(max(J[j])<min(J[j+1]) for j in range(-m,m+1))
    M={(i,-j):mean_rows(J[i],J[-j]) for j in range(m+1) for i in (j,j+1)}
    path=M[0,0]+2*sum(M[j+1,-j]-M[j,-j] for j in range(m+1))
    assert path==1 and max(multiplicity.values())<=2
    path_total, path_distinct=sum(multiplicity.values()),len(multiplicity)
    multiplicity.clear()
    b=1
    rho=c0**(1/3)
    d=(log(power)-2*L/3-2*log(rho))/(b+.5)
    P={j:box(rho*N**(1/3)*exp(d*j),d/20) for j in range(-7,10)}
    Q={j:box(rho**2*N**(2/3)*exp(d*j),d/20) for j in range(-9,8)}
    all_boxes=list(P.values())+list(Q.values())
    assert all(max(A)<min(B) for A,B in zip(all_boxes,all_boxes[1:]))
    assert max(Q[b])<power<min(Q[b+1])
    assert all((p*q<=power)==(i+j<=b) for i in P for j in P
               for p in P[i] for q in P[j])
    A={j:mean(f(p) for p in P[j]) for j in P}
    B={j:mean(f(q) for q in Q[j]) for j in Q}
    M={(i,j):mean_rows(P[i],Q[j]) for i in P for j in Q if i+j in (0,1)}
    assert all(v==1+A[i]+B[j] for (i,j),v in M.items())
    summaries=[]
    for s in range(2,8):
        h=s+b+1
        l=-b
        assert 1+A[-s]==M[-s,s]
        assert 1+A[h]==M[-b,b+1]+sum(M[j+1,-j]-M[j,-j] for j in range(-b,h))
        C={i:A[i]+mean(f(p*q) for p in P[-s] for q in P[i])+(1+A[-s])/2
            for i in range(l,h+1)}
        R={(i,k-i):mean_rows(P[-s],P[i],P[k-i])
             for k in (s,s+1) for i in range(l,h+(k==s+1))}
        assert all(val==C[i]+C[j] for (i,j),val in R.items())
        assert C[h]==A[h]+(1+A[-s])/2
        delta=sum(R[i,s+1-i] for i in range(l,h+1))-sum(R[i,s-i] for i in range(l,h))
        assert delta==2*C[h]
        summaries.append(dict(s=s,lo=l,hi=h,box_pairs=len(R),delta=str(delta)))
    assert max(multiplicity.values())<=2
    return dict(N=N,D=power,J=J,P=P,Q=Q,path=str(path),path_ordered=path_total,
        path_distinct=path_distinct,triple_slices=summaries,
        paired_and_triple_ordered=sum(multiplicity.values()),
        paired_and_triple_distinct=len(multiplicity),max_use=max(multiplicity.values()))

@lru_cache(maxsize=30000)
def split(t):
    counts=Counter(t)
    return tuple((tuple(p for p,a in zip(counts,choice) for _ in range(a)),
                  tuple(p for p,a in zip(counts,choice) for _ in range(counts[p]-a)))
                 for choice in product(*(range(b+1) for b in counts.values())))

def smooth(x):
    if x<=0:return 0.
    if x>=1:return 1.
    a=exp(-1/x)
    return a/(a+exp(-1/(1-x)))

def experiment(K,scale_free):
    c=1/K
    delta=1/(100*K*K)
    def chi(t):return 1-smooth(2*t/delta-1)
    def psi(t):return smooth((t-c-4*delta)/(4*delta))

    def weight(t,terminal_width=None):
        if terminal_width is None:return chi(t)
        if terminal_width<=0:return float(t==0)
        return max(0.,1-t/terminal_width)
    def dif(t,width=None):
        # 独立按不同素数的子集求差分
        a=list(dict(t).values())
        return fsum((-1)**i*weight(fsum(u),width)
                   for i in range(len(a)+1) for u in combinations(a,i))

    @lru_cache(maxsize=100000)
    def q(d):
        j=len(d)
        u=1-fsum(v for _,v in d)
        last=(j==K-1)
        if last and u<c-1e-12:return 0.,0.
        if not last and u<c+4*delta:return 0.,None
        tag=min([0]+[k for k,v in d])-1
        if scale_free:
            for k,v in d:
                if abs(v-u)<1e-12:
                    tag,u=k,v
                    break
        t=d+((tag,u),)
        if last and abs(u-c)<1e-12:
            if scale_free and all(abs(v-c)<1e-12 for _,v in t):
                return -z(j,t),0.
            return 0.,0.
        score=(lambda t:max(t-c,0.)**2) if last else psi
        ratio=score(u)/fsum(score(v) for v in dict(t).values())
        return -z(j,t)*ratio,min(u-c,c/4) if last else None

    def z(k,t):
        terms=[dif(t)]
        for d,m in split(t):
            if not 1<=len(d)<k:continue
            coef,width=q(d)
            if coef:terms.append(coef*dif(m,width))
        return fsum(terms)

    def coeff(m):
        # 逐模数重算 (7)，不访问 m 以外的素因子
        terms=[]
        for d,e in split(m):
            if len(d)>=K or len(set(e))<len(e):continue
            coef,width=q(d) if d else (1.,None)
            if coef:
                terms.append(coef*(-1)**len(e)*weight(fsum(v for _,v in e),width))
        return fsum(terms)

    def test(px,L):
        ell=fsum(log(p) for p in px) if scale_free else L
        t=tuple((p,log(p)/ell) for p in px)
        direct=z(K,t)
        terms=[coeff(m) for m,_ in split(t) if fsum(v for _,v in m)<=1-c+1e-12]
        folded=fsum(terms)
        assert abs(direct-folded)<1e-8,(K,px,scale_free,direct,folded)
        if scale_free and len(px)<=K:
            assert abs(folded-int(len(px)==1))<1e-8,(K,px,folded)
        return folded,max(abs(a) for a in terms)
    return test

def integer_tables(N_values=(4096,10007)):
    out=[]
    for K in range(2,7):
        moving=experiment(K,True)
        fixed=experiment(K,False)
        for N in N_values:
            L=log(N)
            census=Counter()
            maxcoeff=0.
            for x in range((3*N+7)//8,13*N//16+1):
                px=factors(x)
                k=len(px)
                y,m=moving(px,L)
                z,h=fixed(px,L)
                maxcoeff=max(maxcoeff,m,h)
                census['rows']+=1
                census['primes']+=int(k==1)
                if 2<=k<=K:
                    census['low']+=1
                    census['low_repeated']+=int(len(set(px))<k)
                    census['fixed_nonzero']+=int(abs(z)>1e-8)
                    census['moving_nonzero']+=int(abs(y)>1e-8)
                else:
                    census['tail']+=int(k>K)
            for p in (2,3,5,17):
                px=(p,)*K
                testL=K*log(p)-log(.5)
                census['tie_checked']+=1
                moving(px,testL)
                fixed(px,testL)
            assert census['fixed_nonzero']>0 and census['moving_nonzero']==0
            out.append(dict(N=N,K=K,max_coefficient=round(maxcoeff,6),**dict(census)))
    return out

def large_rows():
    # 用 Lucas–Lehmer 证实大素数，令小模数真正落在平滑截断内。
    p=(1<<4423)-1
    assert factors(4423)==(4423,)
    v=4
    for _ in range(4421):v=(v*v-2)%p
    assert v==0
    out=[]
    for K in range(2,7):
        moving,fixed=experiment(K,True),experiment(K,False)
        mids=(1/(100*K*K))*4423
        q=next(q for q in first_primes(50000) if .5<log(q,2)/mids<1) if K>=3 else 1009
        counts=Counter()
        for px in [(2,p),(q,p),(2,2,p),(q,q,p),(q,p,p),(2,3,p),
                   (2,3,5,p),(2,q,p,p),(2,5,q,p,p),(2,3,5,q,p,p,p)]:
            L=fsum(log(t) for t in px)-log(.55)
            moving(px,L)
            fixed(px,L)
            counts['checks']+=1
        out.append(dict(K=K,q=q,in_transition=(.5<log(q,2)/mids<1),**dict(counts)))
    return out

def run():
    return {"standard_library":True,"integer_windows":integer_tables(),
            "large_rows":large_rows(),"prime_boxes":prime_boxes()}

if __name__=="__main__":
    data=run()
    target=ROOT/'kth_check.json'
    if '--verify' in sys.argv:
        assert json.loads(target.read_text())==json.loads(json.dumps(data))
        print('KTH and BOXLOW checks passed')
    elif '--write' in sys.argv:
        target.write_text(json.dumps(data,ensure_ascii=False,indent=2)+'\n')
    else:
        print(json.dumps(data,ensure_ascii=False,indent=2))
