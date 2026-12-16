"""The first distinguishing order can fail to control sums of the same obstructions."""
from collections import Counter
from fractions import Fraction
from itertools import combinations, permutations, product
from math import prod
from pathlib import Path
import json

def sgn(p):return (-1)**sum(i>j for i,j in combinations(p,2))
def codes(d):
    return sorted(range(1<<d),key=lambda i:(i.bit_count(),i))
def factors(x):
    a=[0]
    for v in x:a.extend([t+v for t in a])
    return a

def atom(b,r):
    # An unlabelled sum over *all* choices of an ordered list of divisors.
    k=len(b)
    d=(k-1).bit_length()
    v=codes(d)[:k][::-1]
    wt=[(1<<d)+(1<<j) for j in range(d)]
    t=[x+y for x,y in zip(b,r)]
    u=[sum(x for x,w in zip(t,v) if (w>>j)&1) for j in range(d)]
    score=sum(x*y for x,y in zip(wt,u))
    coeff=(-1)**sum(h.bit_count() for h in v)
    cnt=0
    bill=sum(t[:-1])
    for p in permutations(r):
        a=[x+y for x,y in zip(b,p)]
        f=factors(a)
        sign=sgn(p)
        # Only a rectangular subbox reaching the predicted address is needed.
        picks=[[(x,(-1)**j.bit_count()) for j,x in enumerate(f) if x<=h] for h in u]
        cnt+=sign*prod(sum(w for x,w in P if x==h) for h,P in zip(u,picks))
        assert sum(a[:-1])>=bill
    assert cnt==coeff
    # The smallest exponent of the full alternant, by independently enumerating injective codes.
    best=10**10
    for a in permutations(codes(d),k):
        w=[sum(wt[j] for j in range(d) if (q>>j)&1) for q in a]
        low=sum(i*j for i,j in zip(w,b))+sum(i*j for i,j in zip(sorted(w,reverse=True),r))
        if low<best:best=low
    assert best==score
    return dict(k=k,minimum=d,weights=wt,atom=u,net=cnt,score=score,
                min_sum=sum(u),min_union=bill,den=sum(b))

def difference(x,v):
    y=Counter(x)
    for p,w in x.items():y[tuple(i+j for i,j in zip(p,v))]-=w
    return {p:w for p,w in y.items() if w}

def four():
    # One column of length four. Multiplication by any nonzero proper-merge
    # obstruction in the other column gives the two-sided example.
    root=(81,103,126,151)
    src={root:1}
    dirs=[tuple((i==a)-(i==b) for i in range(4)) for a,b in combinations(range(4),2)]
    extra=[tuple(1 if i in (0,j) else -1 for i in range(4)) for j in range(1,4)]
    for v in dirs:src=difference(src,v)
    assert len(src)==24
    for v in extra:src=difference(src,v)
    assert sum(src.values())==0 and all(all(i<j for i,j in zip(p,p[1:])) for p in src)
    # All two labelled subset sums are hidden, hence the unlabelled pair is hidden too.
    profiles={t:factors(t) for t in src}
    for i,j in product(range(16), repeat=2):
        m=Counter()
        for t,w in src.items():m[profiles[t][i],profiles[t][j]]+=w
        assert not any(m.values())
    # Directly expand order three. The lowest band must contain an unsplit witness.
    N=sum(root)
    low=min(N-t[-1] for t in src)
    g=Counter()
    for t,w in src.items():
        vals=profiles[t]
        for i,j,k in product(range(1,16),repeat=3):
            s=(vals[i],vals[j],vals[k])
            if sum(s)<=low and s[0]<s[1]<s[2]<N-sum(s):
                g[s]+=w*(-1)**(i.bit_count()+j.bit_count()+k.bit_count())
    g={p:w for p,w in g.items() if w}
    target={t[:3]:-w for t,w in src.items() if sum(t[:3])==low}
    assert target and g==target
    # Pay only the union, not the sum. A stricter cost test still rules out two probes.
    return dict(addresses=len(src),directions=dirs+extra,
        raw_two_bit_tables=256,total_positive_mass=sum(max(0,w) for w in src.values()),
        first_cost=str(Fraction(low,N)),third=[[p,w] for p,w in sorted(g.items())])

if __name__=='__main__':
    ex=json.loads(Path(__file__).with_name('ghost93.json').read_text())
    data={k:[atom(v['left'],v['left_shift']),atom(v['right'],v['right_shift'])] for k,v in ex.items()}
    a,b=data['original']
    assert Fraction(a['min_union']+b['min_union'],a['den'])==Fraction(ex['original']['minimum_revealing_cost'])
    # Repeated frequencies cannot separate four colors.
    assert len({sum(c) for c in product((0,1),repeat=2)})==3
    print(json.dumps(dict(minimal=data,mixed=four()),indent=2))
