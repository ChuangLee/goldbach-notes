"""Direct verification of representative certificates. No search, no test generator."""
from collections import Counter
from math import gcd, isqrt
from pathlib import Path
import json, sys

from solve import Column, unit_exponent


def factor(x,B,squarefree):
    assert x
    x=abs(x)
    fac=Counter()
    # Trial over *all* integers. The smallest remaining divisor is prime.
    for p in range(2,B+1):
        if p*p>x:
            break
        while x%p==0:
            x//=p
            fac[p]+=1
    if x>1:
        assert x<=B
        fac[x]+=1
    if squarefree:
        assert all(v==1 for v in fac.values())
    return fac


def check_row(d,mode,v):
    N,t,m,A,B=(d[s] for s in ['N','ell','m','A','B'])
    single=mode=='single'
    first=mode!='rational'
    aux=mode=='include_2_3'
    keep3=(single and d["rule"]=="include_three" and t%3==0)
    if keep3:
        assert t%9!=0
    forbidden=t*(t-4)//(3 if keep3 else 1)
    cols=[]
    rel={}
    finite=Counter()
    mass=h=0
    for a,b,c in v['relation']:
        assert c and 1<=b<=A and gcd(a,b)==1 and abs(a)<=A
        assert a and (single or a>0) and gcd(a-m*b,N)==1
        rel[len(cols)]=c
        cols.append(Column(a,b,(),0))
        mass+=c
        if first:
            F=a*a-t*a*b+t*b*b
            assert gcd(F,forbidden)==1
            for p,e in factor(F,B,not single).items():
                finite[1,p,(a*pow(b,-1,p))%p]+=e*c
        if not single:
            G=a*a-4*a*b+b*b
            assert aux or gcd(G,12)==1
            for p,e in factor(G,B,True).items():
                finite[2,p,(a*pow(b,-1,p))%p]+=e*c
        if mode in ('single','rational'):
            g=a-3*b if single else (t-4)*a-(t-1)*b
            special=3 if single else 2
            for p,e in factor(g,B,not single).items():
                if p==special:
                    h+=e*c
                else:
                    finite[0,p,0]+=e*c
    assert len(cols)==v['terms'] and all(x==0 for x in finite.values())
    x=unit_exponent(cols,rel,t,t,1)[0] if first else 2*h
    y=2*h if single else unit_exponent(cols,rel,4,1,0)[0]
    if mode=='rational':
        assert mass==0 and [x,y]==v['coordinates']
    else:
        assert [mass,x,y]==v['coordinates']
    assert pow(m-1 if first else 2,x,N)==pow(m,y,N)
    return [x,y]


def prime(p):
    return p>=2 and all(p%i for i in range(2,isqrt(p)+1))


def check(d,mode):
    N,t,m,A,B=(d[s] for s in ['N','ell','m','A','B'])
    assert gcd(t,N)==1 and (m*m-t*m+t)%N==0
    if mode!='single':
        assert t>B and prime(t) and 2*t*(t-5)-1==N
        assert (m*m-4*m+1)%N==0 and ((t-4)*m-(t-1))%N==0
        data=d[mode]
        ans=data['result']
    else:
        assert m==3 and t>B
        if d["rule"]=='odd':
            assert prime(t)
        data=ans=d
    target=[1,3] if mode=='rational' else [1,1,2]
    Q=ans['Q']
    assert Q>0 and ans['exponent']==2*Q
    coeff=ans['scaled_solution']
    rows=[r['coordinates'] for r in data['vectors']]
    for r in data['vectors']:
        check_row(d,mode,r)
    assert len(coeff)==len(rows)==len(target)
    assert [sum(c*r[j] for c,r in zip(coeff,rows)) for j in range(len(target))]==[u*Q for u in target]
    assert pow(t,2*Q,N)==1
    if mode!='rational':
        assert pow(t,Q,N)==1
    path=ans.get('steps') or ans.get('chain')
    exp=2*Q
    while exp%2==0:
        exp//=2
    for k,x,z in path:
        assert k==exp and x==pow(t,k,N) and gcd(x-1,N)==z
        exp*=2
    p=ans['factor']
    assert p==path[-1][-1] and N%p==0 and prime(p) and prime(N//p)
    assert min(p,N//p)>max(B,4*A if mode=='single' else 2*A*A)
    return dict(N=N,model=mode,prime_t=prime(t),factors=sorted([p,N//p]),
                rows=len(rows),Q_bits=Q.bit_length(),terms=sum(r['terms'] for r in data['vectors']))


if __name__=='__main__':
    path=Path(sys.argv[1]) if len(sys.argv)>1 else Path(__file__).with_name('certificate.json')
    obj=json.loads(path.read_text())
    out=[]
    for d in obj['two_fields']:
        for mode in ['anchor','include_2_3','rational']:
            out.append(check(d,mode))
    for group in ['one_field','holdout']:
        for d in obj[group]:
            out.append(check(d,'single'))
    assert len(out)==5
    print(json.dumps(out,indent=2))
