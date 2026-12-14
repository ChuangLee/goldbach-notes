"""Integer upper and lower checks. No SciPy, no reliance on solver statuses."""
from collections import Counter
from fractions import Fraction
from math import isqrt
from itertools import chain
import sys

from model import Model, dump, read, start


def prime(v):
    return int(v>=2 and all(v%i for i in range(2,isqrt(v)+1)))


def arithmetic(m):
    N = 65580
    lo = N//4
    starts = list(range(lo|1,lo+N//32-630,2))
    assert sorted(chain.from_iterable(m.ids))==starts
    w = {a:pair for group,pair in zip(m.ids,m.words) for a in group}
    for j,a in enumerate(starts):
        b = starts[(j+int(m.tag=='rolled'))%len(starts)]
        assert w[a]==(sum(prime(a+210*i)<<i for i in range(4)),
                      sum(prime(N-b-210*i)<<i for i in range(4)))


def materialize(m,z,k):
    low,high,d = m.validate(z)
    assert low<=k<=high
    arms = [[],[]]
    fill = k-low
    for ids,v in zip(m.ids,z):
        pad = min(fill,(len(ids)-abs(v))//2)
        fill -= pad
        plus = max(0,v)+pad
        arms[0].extend(ids[:plus])
        arms[1].extend(ids[plus:abs(v)+2*pad])
    assert not fill and len(arms[0])==len(arms[1])==k
    return arms


def witness(m,arms,sites=False):
    assert len(arms)==2 and len(arms[0])==len(arms[1])>0
    assert all(type(x)==int for a in arms for x in a)
    width = 4 if sites else 1
    assert len({x+210*j for a in arms for x in a for j in range(width)})==2*width*len(arms[0])
    index = {v:w for w,group in zip(m.words,m.ids) for v in group}
    a,b = [[index[id] for id in group] for group in arms]
    for t in range(16):
        def hist(group):
            return Counter((x&(15-t))|(y&t) for x,y in group)
        assert hist(a)==hist(b)
    return [sum((x&y).bit_count() for x,y in side) for side in [a,b]]


def upper(m,tree,k,sites=False):
    # A leaf has [den,mu,coeffs,site_prices]. A split has [index,pivot,left,right].
    addr = sorted((a,i) for i,group in enumerate(m.ids) for a in group) if sites else None
    cap = [1]*len(addr) if sites else m.c
    n = len(cap)
    lo,hi = [0]*(2*n),cap*2
    def visit(node):
        v,t,a,b = node
        assert type(v)==type(t)==int
        if len(a)!=81:
            assert 0<=v<2*n and lo[v]<=t<hi[v]
            old = hi[v]
            hi[v] = t
            x = visit(a)
            hi[v] = old
            old = lo[v]
            lo[v] = t+1
            y = visit(b)
            lo[v] = old
            return max(x,y)
        assert v>0 and t>=0
        r = m.residual([v]+a)
        val = 2*k*t
        if sites:
            prices = dict(b)
            assert len(prices)==len(b) and all(type(u)==type(p)==int and p>=0 for u,p in b)
            val += sum(prices.values())
            # Each site is consumed at most once. For all remaining box constraints,
            # maximize the residual coefficient independently on its interval.
            for j,(u,i) in enumerate(addr):
                paid = sum(prices.get(u+210*l,0) for l in range(4))
                for idx,s in [(j,1),(j+n,-1)]:
                    q = s*r[i]-t-paid
                    val += q*(hi[idx] if q>=0 else lo[idx])
        else:
            assert not b
            for i,d in enumerate(r):
                space = cap[i]-lo[i]-lo[n+i]
                if space<0:
                    return -1
                # First buy both lower bounds. At most one marginal coefficient is positive.
                for idx,q in ((i,d-t),(n+i,-d-t)):
                    val += q*lo[idx]+max(0,q)*min(hi[idx]-lo[idx],space)
        return val//v
    return visit(tree)


def tail(m,doc,binary):
    goals = doc['goals']
    assert len(goals)==55 and all(type(i)==int and i>=0 for i in goals)
    assert sorted(goals)==goals
    for p in doc['prices']:
        assert max(m.packet(p))<=10**9
    proc = start(binary,m,'verify',goals,doc['prices'])
    proc.stdin.close()
    lines = []
    for line in proc.stdout:
        if line.startswith('?'):
            proc.kill()
            raise AssertionError('uncovered omission '+line)
        lines.append(list(map(int,line.split())))
    assert proc.wait()==0 and lines==doc['histogram'] and lines
    return {s:goals[s] for s,nt,count in lines if nt or count}


def check(tag,binary):
    m = Model(tag)
    arithmetic(m)
    proof = read('front-'+tag)
    assert m.sha==proof['sha']
    total = sum(m.c)
    bounds = tail(m,read('tail-'+tag),binary)
    end = (total-min(bounds))//2
    mid = upper(m,proof['plateau'],total//2)
    profile = []
    examples = {}
    candidates = [(*m.validate(z),z) for z in proof['seeds']]
    for k in range(1,end+1):
        limit = mid
        row = proof['short'].get(str(k))
        if row:
            limit = min(limit,upper(m,row['tree'],k))
            assert limit==row['gap']
        unused = total-2*k
        if unused<=m.cut:
            limit = min(limit,max(d for s,d in bounds.items() if s<=unused))
        z = next(z for l,h,d,z in candidates if l<=k<=h and d==limit)
        arms = materialize(m,z,k)
        a,b = witness(m,arms)
        assert a-b==limit
        profile.append(limit)
        if k in (3,18,20,34,end):
            examples[k] = dict(totals=[a,b],arms=arms)
    ratio = max(Fraction(d,k) for k,d in enumerate(profile,1))
    maxima = [i for i,d in enumerate(profile,1) if d==max(profile)]
    peak = [i for i,d in enumerate(profile,1) if d==i*ratio]
    return dict(sha=m.sha,sizes=total//2,feasible=end,gaps=profile+[None]*(total//2-end),
                peak=str(ratio),at=peak,maximum=max(profile),first=min(maxima),last=max(maxima),
                examples=examples,omitted=bounds)


def packed(result):
    m = Model('real')
    p = read('packed')
    a,b = witness(m,p['arms'],True)
    k = len(p['arms'][0])
    assert k==18 and a-b==22
    # The LP multiplier for mass is nonnegative, so the same price applies to any size.
    limits = []
    for i,v in enumerate(result['gaps'],1):
        if v is None:
            continue
        if i*22>=18*v:
            continue
        tree = p.get('at'+str(i),p['ray'])
        bound = upper(m,tree,i,True)
        assert i*22>=18*bound
        limits.append([i,v,bound])
    return dict(peak='11/9',attained=k,totals=[a,b],strictly_larger_excluded=limits,
                sites_per_side=4*k*2)


def zero(tag):
    m = Model(tag)
    out = {}
    entries = read('zero')[tag]
    for stat in ('positive','pairs'):
        row = entries[stat]
        arms = row['arms']
        a,b = witness(m,arms,tag=='real')
        assert b==0
        den,*p,cap = row['price']
        assert len(p)==81 and all(type(v)==int for v in row['price']) and den>0
        weight = [int(g>0) if stat=='positive' else g for g in m.g]
        for j,col in enumerate(m.columns):
            q = sum(p[i] for i in col)
            assert q>=weight[j]*den
            if not m.g[j]:
                assert q<=cap
        w = {v:t for group,t in zip(m.ids,weight) for v in group}
        value = sum(w[id] for id in arms[0])
        assert value*den==len(arms[0])*cap
        out[stat] = dict(peak=str(Fraction(cap,den)),value=value,size=len(arms[0]),totals=[a,b])
    return out


def floors(tag):
    from itertools import product
    m = Model(tag)
    doc = read('floors')[tag]
    assert len(doc)==4
    out = []
    for d,record in enumerate(doc,1):
        scale,*p = record['price']
        assert all(type(v)==int for v in record['price']) and scale>0
        selectors = [(u,v) for u,v in product(range(16),repeat=2)
                     if not u&v and (u|v).bit_count()<=d]
        assert len(selectors)==len(p)
        def eval_at(x,y):
            return [int((x&u)==u and (y&v)==v) for u,v in selectors]
        def price(x,y):
            return sum(a*b for a,b in zip(p,eval_at(x,y)))
        for x,y in product(range(16),repeat=2):
            assert price(x,y)<=scale*(x&y).bit_count()
        def accumulate(rows):
            moments = [0]*len(p)
            for x,y,c in rows:
                assert all(type(a)==int for a in (x,y,c)) and 0<=x<=15 and 0<=y<=15 and c>0
                for j,v in enumerate(eval_at(x,y)):
                    moments[j] += c*v
            return moments
        original = accumulate((x,y,c) for (x,y),c in zip(m.words,m.c))
        assert original==accumulate(record['counts'])
        floor = sum((x&y).bit_count()*c for x,y,c in record['counts'])
        assert floor*scale==sum(a*b for a,b in zip(original,p))
        out.append(floor)
    return out


def continuous(real):
    m = Model('real')
    out,miss = [],[]
    for k,((den,mu,p),(scale,*z)) in enumerate(read('continuous'),1):
        assert type(mu)==type(scale)==int and mu>=0 and scale>0 and len(z)==m.n
        assert all(type(v)==int and abs(v)<=c*scale for v,c in zip(z,m.c))
        assert all(sum(i*j for i,j in zip(row,z))==0 for row in m.A)
        assert sum(map(abs,z))<=2*k*scale
        v = Fraction(sum(a*b for a,b in zip(m.g,z)),scale)
        r = m.residual([den]+p)
        assert v*den==2*k*mu+sum(c*max(0,abs(i)-mu) for c,i in zip(m.c,r))
        out.append(str(v))
        if v//1!=real['gaps'][k-1]:
            miss.append(k)
    assert len(out)==real['first']
    return dict(values=out,miss=miss,count=len(miss))


if __name__=='__main__':
    if not __debug__:
        raise RuntimeError('enable assertions')
    result = {k:check(k,sys.argv[1]) for k in ('real','rolled')}
    result['disjoint'] = packed(result['real'])
    result['zero'] = {k:zero(k) for k in ('real','rolled')}
    result['floors'] = {k:floors(k) for k in ('real','rolled')}
    result['continuous'] = continuous(result['real'])
    print(dump(result))
