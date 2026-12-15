"""Verify all rows without a primality oracle or the generator's cycle code."""
from math import isqrt,prod,gcd,factorial
from collections import Counter
from functools import lru_cache
from pathlib import Path
from itertools import combinations
import json,sys

HERE=Path(__file__).resolve().parent


def primes(limit):
    a=bytearray([1])*(limit+1)
    a[:2]=bytes(2)
    for j in range(2,isqrt(limit)+1):
        if a[j]:
            a[j*j::j]=bytes((limit-j*j)//j+1)
    return [p for p,x in enumerate(a) if x]


def audit(data):
    N=data['N']
    P=primes(isqrt(N))
    assert N%2==0
    @lru_cache(None)
    def split(x):
        out=[]
        for p in P:
            if p*p>x:
                break
            while x%p==0:
                out.append(p)
                x//=p
        if x>1:
            out.append(x)
        return tuple(out)

    @lru_cache(None)
    def escape(q):
        # Multiples of q are the whole class. One black neighbor kills it.
        for t in range(1,N//q+1,2):
            n=N-t*q
            r=split(n)
            if not r or r[-1]**2<=N or N%r[-1]==0:
                assert prod(r)==n
                return [t,list(r)]
        return None

    keys=set()
    ns=set()
    tables=[Counter(),Counter()]
    joint=[Counter(),Counter()]
    rows=[]
    segments=[]
    first=[0,0]
    second=[0,0]
    total=[0,0]
    gain=[0,0]
    for group in data['groups']:
        m=group['m']
        q={tuple(t):p for t,p in group['slot']}
        assert len(q)==len(group['slot']) and len(set(q.values()))==len(q)
        assert all(split(p)==(p,) and gcd(p,N)==1 for p in q.values())
        assert not set(q.values())&keys
        keys.update(q.values())
        assert len(q)==sum(factorial(m)//factorial(m-k)//k for k in range(1,m+1))
        assert all(t[0]==min(t) and len(set(t))==len(t) and set(t)<=set(range(m)) for t in q)

        def divide(left):
            if not left:
                yield []
                return
            for cycle,v in q.items():
                if cycle[0]==min(left) and set(cycle)<=left:
                    for rest in divide(left-set(cycle)):
                        yield [v]+rest
        count=0
        diff=Counter()
        sub=[0,0]
        wp=[0,0]
        for factors in divide(set(range(m))):
            count+=1
            n=prod(factors)
            p=N-n
            assert n not in ns and N<3*p and p*2<N and split(p)==(p,)
            ns.add(n)
            k=len(factors)
            side=(m-k)%2
            actual=k==1
            w=max(factors)
            live=w*w>N
            black=escape(w) if live else None
            next_live=live and black is None
            total[side]+=1
            gain[side]+=actual
            sub[side]+=actual
            first[side]+=live
            wp[side]+=live
            second[side]+=next_live
            for t in range(k+1):
                for vals in combinations(factors,t):
                    d=prod(vals)
                    tables[side][d]+=1
                    diff[d]+=1-2*side
                    if live:
                        joint[side][d]+=1
            rows.append(dict(group=len(segments),n=n,p=p,side=side,factors=factors,
                white=live,next=next_live,prime=actual,escape=black))
        assert count==factorial(m)
        segments.append(dict(m=m,prime=sub,white=wp,
                             first=min(d for d,c in diff.items() if c)))
        assert sub[0]-sub[1]==(-1)**(m-1)*factorial(m-1)
        assert wp[0]-wp[1]==(-1)**(m-2)*factorial(m-2)

    def conflict(A,B):
        d=min(k for k in set(A)|set(B) if A[k]!=B[k])
        return [d,A[d],B[d]]
    low=conflict(*tables)
    both=conflict(*joint)
    assert sum(total)==len(rows)==len(ns)
    assert first[0]==first[1] and gain[0]!=gain[1] and low[0]**10>N**7
    assert both[0]**10<=N**7
    return dict(N=N,groups=segments,used_primes=len(keys),counts=total,prime=gain,
                white=first,second=second,first_d=low,joint=both,checked=len(set(tables[0])|set(tables[1])),
                misses=[r['n'] for r in rows if r['next']!=r['prime']],rows=rows)


if __name__=='__main__':
    if not __debug__:
        raise RuntimeError('keep assertions enabled')
    r=audit(json.loads((HERE/'permutation.json').read_text()))
    print({k:v for k,v in r.items() if k!='rows'})
    raw=json.dumps(r,indent=2,sort_keys=True)+'\n'
    path=HERE/'permutation-audit.json'
    if '--check' in sys.argv:
        assert path.read_text()==raw
    else:
        path.write_text(raw)
