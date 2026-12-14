"""Challenge the directed selector rule with the full raw-address solver."""
from collections import Counter
from fractions import Fraction
from itertools import product
from random import Random
from snap import read,emit,terms
from schedule import Jobs,profile,combine,select


EXTRA=dict(meet=[['a','b']],join=[['a'],['b']])


def active(g):
    from pivotal import families
    return sorted({x for paths in families(g.values()) for t in paths for x in t})


def rates(g,world):
    return [[x,*world[x]] for x in active(g)]


def summarize(g,w,extra):
    return profile(g,dict(rates=rates(g,w),extra=extra))


def challenge(a,b,extra,w,bits,hidden=()):
    x,y=summarize(a,w,extra),summarize(b,w,extra)
    omit=set(hidden)|set(bits)
    for z in (x,y):
        z['rates']=[row for row in z['rates'] if row[0] not in hidden]
    g=select(a,b,bits)
    d=summarize(g,w,extra)
    d['rates']=[row for row in d['rates'] if row[0] not in omit]
    m=combine(x,y,dict(selectors=[w[t] for t in bits]))
    assert m==d,(a,b,bits,w,m,d)
    q=Jobs(g,extra,rates=rates(g,w))
    try:
        top=q.price(q.universe)[1]
        assert all(can==q.expanded for i,can,l,h in top)
        return m,[q.xs[i] for i,can,l,h in top],q.price.cache_info().currsize
    finally:
        q.close()


def small():
    # For each first variable in 3-input majority the remaining two tests
    # evaluate an AND or an OR. Independently choose their best order.
    def q(r):
        return Fraction(r[0],r[1])
    def first(a,b,c):
        both=min(b[2]+q(b)*c[2],c[2]+q(c)*b[2])
        either=min(b[2]+(1-q(b))*c[2],c[2]+(1-q(c))*b[2])
        return a[2]+q(a)*either+(1-q(a))*both
    def coordinate(z,bit):
        return z[2]/(q(z) if bit else 1-q(z))
    pool=[[u,d,c] for u,d in [(1,4),(1,2),(3,4)] for c in (1,2,3)]
    copy=dict(a=[[0]])
    totals=Counter()
    witness=None
    for x,s,t in product(pool,repeat=3):
        w=[x,s,t]
        formula=s[2]+t[2]+(q(s)*(1-q(t))+(1-q(s))*q(t))*x[2]
        best=min(first(*w[i:],*w[:i]) for i in range(3))
        condition=all(coordinate(x,j)>=coordinate(k,j) for j in (0,1) for k in (s,t))
        assert (best==formula)==condition
        leaf=summarize(copy,w,{})
        g=select(copy,copy,[1,2])
        assert best==Fraction(*summarize(g,w,{})['mean'])
        try:
            stated=combine(leaf,leaf,dict(selectors=[s,t]))
        except ValueError as e:
            assert 'price bound' in str(e) and not condition and best<formula
            totals['lower']+=1
            if witness is None:
                witness=dict(rates=w,free=[best.numerator,best.denominator],
                             selector_first=[formula.numerator,formula.denominator])
        else:
            assert condition and best==Fraction(*stated['mean'])
            totals['pass']+=1
    print('sharp triples',totals,witness,flush=True)
    return dict(totals=totals,first=witness)


def literals():
    g=read('../X35/lift')['pilot']['left']
    literal=dict(a=[[1]],b=[[1]])
    cases=[]
    for s,t in product([[3,4,1],[1,2,1],[1,4,1]],repeat=2):
        w=[[1,2,2]]*5+[s,t]
        for left in (True,False):
            a,b=(literal,g) if left else (g,literal)
            out,top,_=challenge(a,b,EXTRA,w,[5,6])
            allowed=(s[0:2]==[3,4] and t[0:2]==[1,4]) if left else (
                t[0:2]==[3,4] and s[0:2]==[1,4])
            assert (out['raw']['a']==0)==allowed
            assert (1 in top)==allowed
            cases.append([s,t,left,out,top])
    print('directed copies',len(cases),sum(1 in r[-1] for r in cases),flush=True)
    return cases


def random_cases():
    rng=Random(36704)
    counts=Counter()
    checked=[]
    for m in range(1,4):
        names='abc'[:m]
        extra={} if m==1 else dict(all=[list(names)],any=[[k] for k in names])
        for j in range(36):
            n=2+j%3
            def leaf():
                if rng.random()<.25:
                    x=rng.randrange(n)
                    return {k:[[x]] for k in names}
                return {k:[sorted(rng.sample(range(n),rng.randint(1,n)))
                           for _ in range(1+rng.randrange(4))] for k in names}
            def price(minimum):
                return [rng.choice([1,2,3]),4,rng.randint(minimum,minimum+2)]
            w=[price(10) for _ in range(n)]+[price(3) for _ in range(4)]+[[1,2,1]]*2
            # Every payload has both ratios >= 40/3. At cost 5 a 3/4
            # selector would exceed it, so use 2 or 3 at the middle layer.
            w[n:n+4]=[[r[0],4,2+rng.randrange(2)] for r in w[n:n+4]]
            a,b,c,d=(leaf() for _ in range(4))
            ab,cd=[n,n+1],[n+2,n+3]
            hi,lo=select(a,b,ab),select(c,d,cd)
            left=challenge(a,b,extra,w,ab)
            right=challenge(c,d,extra,w,cd)
            final=challenge(hi,lo,extra,w,[n+4,n+5],ab+cd)
            assert final[0]==combine(left[0],right[0],dict(selectors=w[-2:]))
            checked.extend([left,right,final])
            counts.update(single=2,nested=1,states=left[2]+right[2]+final[2])
    print('heterogeneous',counts,flush=True)
    return dict(counts=counts,sha=terms.digest(checked))


def trees():
    index=read('../X35/research')
    order=Counter(i for g in index['addresses'] for i,t in g['maps'] for _ in t)
    out=[]
    for r in ([1,4,1],[3,4,1]):
        totals=Counter()
        rows=[]
        for i,t in enumerate(index['tables']):
            a=t['raw']
            b=dict(a=a['b'],b=a['a'])
            x=profile(a,dict(extra=EXTRA,rates=r))
            z,top,n=challenge(a,b,EXTRA,[r]*10,[8,9])
            count=order[i]
            totals.update(tables=1,slices=count,states=n,original=count*min(x['raw'].values()),
                          asymmetric=count*int(len(set(x['raw'].values()))>1),
                          swap=count*min(z['raw'].values()),expanded=count*min(z['expanded'].values()))
            rows.append([x,z,top])
        assert totals['slices']==14093
        print(r,totals,flush=True)
        out.append(dict(rate=r,totals=totals,hash=terms.digest(rows)))
    return out


if __name__=='__main__':
    emit('weighted',dict(triples=small(),copies=literals(),overlap=random_cases(),trees=trees()))
