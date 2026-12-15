"""Joint first-white / divisor readout on an actual central Goldbach window."""
import json
from math import isqrt,gcd
from pathlib import Path
import sys
import numpy as np

HERE=Path(__file__).resolve().parent
sys.path.insert(0,str(HERE.parents[1]/'x/kg'))
import independent


def sieve(N):
    p=np.ones(N+1,dtype=np.bool_)
    p[:2]=False
    for j in range(2,isqrt(N)+1):
        if p[j]:
            p[j*j::j]=False
    return p


def column(N,p,s):
    # n in (N/2,2N/3), n=sQ, Q prime above sqrt(N), N-n prime.
    low=max(N//(2*s),isqrt(N))+1
    high=(2*N-1)//(3*s)
    if high<low or gcd(N,s)>1:
        return low,np.zeros(0,dtype=np.bool_)
    return low,p[low:high+1] & p[N-low*s:N-(high+1)*s:-s]


def counts(N,p):
    return [int(np.count_nonzero(column(N,p,s)[1]))
            for s in range(1,isqrt(4*N)//3+1)]


def rows(N,p,x):
    out=[]
    for s,num in enumerate(x,1):
        if not num:
            continue
        low,v=column(N,p,s)
        for j in np.flatnonzero(v)[:num]:
            out.append(s*(low+int(j)))
    return sorted(out)


def witness(N,p,data,plan):
    W=independent.rivals(data,plan)
    R=len(data['known'])
    A,B=[rows(N,p,x) for x in W]
    for U in (A,B):
        assert all(p[N-n] and 3*n<2*N and 2*n>N for n in U)
        assert len(U)==len(set(U))
        for n in U:
            # Verify the actual first-step color by stripping small factors.
            u=n
            for i in range(2,isqrt(N)+1):
                while u%i==0:
                    u//=i
            assert u>isqrt(N) and p[u] and N%u
    assert all(sum(n%d==0 for n in A)==sum(n%d==0 for n in B)
               for d in range(1,R+1))
    assert sum(int(p[n]) for n in A)-sum(int(p[n]) for n in B)==plan['lower']['diameter'][0]
    return [A,B]


def block(N,p,save):
    caps=counts(N,p)
    if save:
        ordinary=[0]*len(caps)
        for u in range(N//3+1,N//2):
            if not p[u]:
                continue
            n=N-u
            v=n
            for d in range(2,isqrt(N)+1):
                while v%d==0:
                    v//=d
            if v>1:
                ordinary[n//v-1]+=1
        assert ordinary==caps
    record=dict(N=N,rows=sum(caps),primes=caps[0],caps=caps,points=[])
    examples=[]
    for c in (40,50,58,60,63,65):
        R=isqrt(N*c*c)//100
        spec=dict(caps=caps,matrix='divisors',known=list(range(R)))
        r=independent.solve(spec,tighten=False)
        top=r['upper']
        base=r['lower']
        assert len(caps)<=2*R
        u,v=independent.rivals(spec,r)
        _,_,_,U=independent.system(spec)
        assert independent.apply(U,u)[:R]==independent.apply(U,v)[:R]
        assert u[0]-v[0]==base['diameter'][0]
        record['points'].append(dict(c=c,R=R,exact=r['full'],
            upper=top,lower=base,overload=r['contention'],
            single=sum(abs(a)*s for j,a,w,s,t in r['axes']),
            max_free=top['diameter'][0],packed=base['diameter'][0]))
        if save:
            examples.append(dict(N=N,c=c,spec=spec,worlds=witness(N,p,spec,r)))
    return record,examples


def run():
    table=sieve(2**26+2)
    cases=[]
    ex=[]
    for j in range(18,27,2):
        for N in (2**j,2**j+2,2310*(2**j//2310)):
            row,examples=block(N,table,j==18)
            cases.append(row)
            ex+=examples
    hist=[]
    for i,c in enumerate((40,50,58,60,63,65)):
        A=[r['points'][i] for r in cases]
        hist.append(dict(c=c,exact=sum(r['exact'] for r in A),
            positive=sum(r['packed']>0 for r in A),
            joint_loss=sum(r['packed']<r['single'] for r in A),
            upper=sum(r['max_free'] for r in A),lower=sum(r['packed'] for r in A)))
    return dict(summary=hist,cases=cases),ex


if __name__=='__main__':
    result,examples=run()
    for name,data in [('border',result),('border-witness',examples)]:
        dest=HERE/(name+'.json')
        text=json.dumps(data,sort_keys=True,separators=(',',':'))+'\n'
        if '--check' in sys.argv:
            assert dest.read_text()==text
        else:
            dest.write_text(text)
    print(result['summary'])
    for row in result['cases']:
        print(row['N'],[(r['packed'],r['max_free']) for r in row['points']])
