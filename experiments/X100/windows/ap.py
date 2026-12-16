"""Paired smooth-window audit. Python >=3.9 and a C++17 compiler."""
from bisect import bisect_left
from math import gcd, isqrt, prod
from pathlib import Path
from random import Random
from subprocess import Popen, PIPE, check_call
from tempfile import TemporaryDirectory
import hashlib
import json
import os
import sys


def primes(b):
    tab=bytearray([1])*(b+1)
    for a in range(2,isqrt(b)+1):
        if tab[a]:
            tab[a*a::a]=bytes((b-a*a)//a+1)
    return [p for p in range(isqrt(b)+1,b+1) if tab[p]]


def slow(n,p,K):
    for i in p:
        if K%i and n%i==0:
            n//=i
    return n==1


def checker(c):
    def hits(n,q,B,K,W):
        assert 0<n<n+q*W<2**128 and 0<K<2**128
        c.stdin.write(f'{n} {q} {B} {K} {W}\n')
        c.stdin.flush()
        row=c.stdout.readline()
        assert row.endswith('\n'), (n,q,B,K,W)
        return list(map(int,row.split()))
    return hits


def quick(hits):
    rng=Random(20507)
    total=0
    prime=18446744073709551557
    for j in range(60):
        n,q,B,K,W=rng.randrange(1,9000),rng.randrange(1,170),rng.randrange(10,300),rng.randrange(1,110),1024
        if j%6==0: n,q=19*n,19*q
        if j%7==0: n,q=n+prime,prime
        if j%8==0: n=1
        if j==0: n,q,B,K,W=1,1,35,1,(1<<17)+4
        ps=primes(B)
        expected=[i for i in range(W) if slow(n+q*i,ps,K)]
        actual=hits(n,q,B,K,W)
        assert expected==actual,(n,q,B,K,expected[:12],actual[:12])
        total+=len(expected)
    # Products above 2^64 with a known smooth address, in front and across a chunk boundary.
    P=primes(1<<16)
    n=prod(P[-6:])
    assert n>2**64
    q=101
    J=(1<<17)+31
    for j in (0,J):
        assert j in hits(n-j*q,q,1<<16,1,J+2)
        assert j not in hits(n-j*q,q,1<<16,P[-1],J+2)
    return {'direct':(1<<17)+4+59*1024,'hits':total,'big_checks':4}


def nextprime(x):
    # Deterministic trial division. The generator uses only small inputs.
    x|=1
    while any(x%p==0 for p in range(3,isqrt(x)+1,2)): x+=2
    return x


def croot(n):
    a=1<<((n.bit_length()+2)//3)
    while (a-1)**3>=n:
        a=min(a-1,(2*a+n//(a*a))//3+1)
    return a


def make(rng,cfg,P):
    # Cubic base-m condition f(m)=N, real derivative step 6 ell (m-a).
    b,w,h=cfg
    B=1<<b
    while True:
        p,r=[nextprime(rng.randrange(1<<(3*h//2-1),1<<(3*h//2))) for _ in range(2)]
        N=p*r
        m=croot(N)
        assert (m-1)**3<N<=m**3
        N_=N
        f=[]
        while N_:
            N_,v=divmod(N_,m)
            f.append(v)
        if len(f)<3 or p==r:continue
        # A degree-3 monic lift with a signed coefficient at X^2.
        if len(f)==3:f[-1]-=m;f.append(1)
        assert len(f)==4 and sum(f[j]*m**j for j in range(4))==N
        ell=P[rng.randrange(bisect_left(P,B//2+1),len(P))]
        a=rng.randrange(1,min(1024,m//16))
        q=6*ell*(m-a)
        C=sum(f[j]*a**j for j in range(4))
        if gcd(q,C)==1 and m>12*a:break
    t=rng.randrange(1<<w,1<<(w+1))
    n=q*t-C
    assert n>0
    K=prod(rng.sample(P[:30],3))
    return [n,q,B,K],dict(N=N,m=m,f=f,C=C,ell=ell,a=a,t=t)


def digest(ids):
    return hashlib.sha256(','.join(map(str,ids)).encode()).hexdigest()[:20]


def compare(ids,span,levels):
    # Adjacent W and W subwindows, and same-size pairs separated by span/2.
    result=[]
    for j in levels:
        W=1<<j
        blocks=span//W
        br=[bisect_left(ids,i*W) for i in range(blocks+1)]
        cnt=[b-a for a,b in zip(br,br[1:])]
        half=blocks//2
        result.append([[sum((a-b)**2 for a,b in pairs),
                         max(abs(a-b) for a,b in pairs),
                         sum(a*b==0 and a+b>0 for a,b in pairs),
                         sum(a+b>0 for a,b in pairs),
                         sum((a-b)**2>=9*(a+b)>0 for a,b in pairs)]
                         for pairs in [list(zip(cnt[::2],cnt[1::2])),list(zip(cnt[:half],cnt[half:]))]])
    return result


def aggregate(records,levels,span):
    total=sum(a['hits'] for a in records)
    rows={}
    for u,j in enumerate(levels):
        W=1<<j
        out=[]
        for k in range(2):
            varsum,peak,lost,nz,large=zip(*(a['paired'][u][k] for a in records))
            # The ratio equals 1 in expectation under iid rare Bernoulli trials, up to 1-density.
            out.append([round(sum(varsum)/max(1,total),6),max(peak),sum(lost),sum(nz),sum(large)])
        rows[j]=out
    return dict(size=len(records),hits=total,addresses=span*len(records),
                span_ppm_max=max(a['span_ppm'] for a in records),by_log2_W=rows)


def drift(ids,span,rng):
    # Same count and positions, an independent cyclic translation.
    t=rng.randrange(1,span)
    rot=sorted((x+t)%span for x in ids)
    return rot,t


def run(hits,mode):
    obj=dict(quick=quick(hits))
    if mode=='quick':return obj
    spec={'train':[(14,30,15),(16,31,19),(17,32,21)],
          'test':[(15,33,18),(17,35,22),(18,36,23)]}
    levels=[11,13,15,17,19,20]
    span=1<<21
    nrep=24 if mode=='full' else 2
    obj.update(mode=mode,levels=levels,span=span,replicates=nrep,config=spec,groups={},
               columns=['SSE/hits','max_gap','one_empty','nonempty_pairs','3sigma_pairs'])
    for g,(tag,cs) in enumerate(spec.items()):
        rng=Random(7650017+g)
        control=Random(9320821+g)
        for cfg in cs:
            b,w,h=cfg
            P=primes(1<<b)
            records,offset=[],[]
            for i in range(nrep):
                args,d=make(rng,cfg,P)
                n,q,B,K=args
                ids=hits(*args,span)
                shifted,t=drift(ids,span,control)
                base=dict(hits=len(ids),span_ppm=(q*(span-1)*10**6+n-1)//n)
                records.append(dict(**base,args=args,base=d,hash=digest(ids),first=ids[:3],
                                    shift=t,paired=compare(ids,span,levels)))
                offset.append(dict(**base,paired=compare(shifted,span,levels)))
                # At a fixed allowed prime g, g*n must use the predicate with g banned on n.
                if i<2:
                    p=next(x for x in P if K%x)
                    a=hits(n*p,q*p,B,K,span)
                    r=hits(n,q,B,K*p,span)
                    assert a==r and not hits(n*p,q*p,B,K*p,span)
                    assert not hits(2*n,2*q,B,K,span)
                    records[-1]['control']=dict(g=p,reduced=len(a),removed=len(ids)-len(a),
                                                banned=0,small_factor=0)
            obj['groups'][tag+'-'+str(b)]=dict(same=aggregate(records,levels,span),
                                                rotated=aggregate(offset,levels,span),records=records)
    return obj


def main(mode):
    base=Path(__file__).resolve().parent
    with TemporaryDirectory() as tmp:
        exe=Path(tmp)/'ap'
        check_call([os.environ.get('CXX','c++'),'-O3','-std=c++17',base/'ap.cpp','-o',exe])
        with Popen([exe],stdin=PIPE,stdout=PIPE,text=True) as c:
            obj=run(checker(c),mode)
            c.stdin.close()
            assert c.wait()==0
    print(json.dumps(obj,sort_keys=True,ensure_ascii=False,separators=(',',':')))


if __name__=='__main__':
    mode=sys.argv[1] if len(sys.argv)>1 else 'quick'
    assert mode in ('quick','full','pilot')
    main(mode)
