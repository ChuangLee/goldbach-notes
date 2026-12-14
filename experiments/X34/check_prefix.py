"""Verify by independent counting, Kraft profiles and intervals between ideals.

No compiler modules. The goldbach checks use direct balanced-word truth tables.
"""
from bisect import insort
from collections import Counter
from functools import lru_cache
from itertools import combinations

from check_decode import classify,grid,targets
from check_scale import mask,members,subsets,truth
from verify import read,save


def binary(weights,h):
    """Optimal unrestricted full binary shapes with h levels of edges."""
    w=sorted(weights,reverse=True)
    n=len(w)
    sums=[0]
    for v in w:
        sums.append(sums[-1]+v)
    @lru_cache(None)
    def price(start,slots,d):
        left=n-start
        if not slots or slots>left or left>slots<<d:
            return float('inf')
        if left==slots:
            return 0
        return min(sums[n]-sums[start+i]+price(start+i,2*(slots-i),d-1) for i in range(slots))
    return price(0,1,h)


def coordinate(labels,w):
    @lru_cache(None)
    def solve(idx):
        if len(idx)==1:
            return 0
        fees=[]
        for j in range(len(labels[0])):
            yes=tuple(i for i in idx if labels[i][j])
            no=tuple(i for i in idx if not labels[i][j])
            if yes and no:
                fees.append(solve(yes)+solve(no))
        return sum(w[i] for i in idx)+min(fees)
    return solve(tuple(range(len(w))))


def ordered_bound(labels,w,known):
    """Every prefix of an oriented leaf order is an ideal of the *whole* set.

    Use an interval [a,b) of cumulative downsets, splitting only at intermediate
    ideals. Eliminate intervals by a binary merge bound, independent of ordering.
    """
    codes=[mask(j for j,v in enumerate(a) if v) for a in labels]
    n=len(codes)
    full=(1<<n)-1
    down=[mask(i for i,c in enumerate(codes) if c&y==c) for y in codes]
    ideals={0}
    for d in down:
        ideals|={s|d for s in ideals}
    ideals=sorted(ideals)
    @lru_cache(80000)
    def bound(s):
        left=sorted(w[i] for i in members(s))
        loss=0
        while len(left)>1:
            v=left.pop(0)+left.pop(0)
            loss+=v
            insort(left,v)
        return loss
    # Prove a lower bound, returning an exact value for any better answer.
    @lru_cache(80000)
    def attempt(a,b,limit):
        if bound(a^b)>=limit:
            return limit
        if (a^b).bit_count()==1:
            return 0
        charge=sum(w[i] for i in members(a^b))
        for m in ideals:
            if not a<m<b or m&a!=a or m&b!=m:
                continue
            room=limit-charge-bound(m^b)
            if bound(a^m)>=room:
                continue
            l=attempt(a,m,room)
            if l==room:
                continue
            r=attempt(m,b,limit-charge-l)
            limit=min(limit,charge+l+r)
        return limit
    assert attempt(0,full,known)==known
    return [len(ideals),attempt.cache_info().misses]


def law(groups,order):
    """Count the simultaneous failures on every subset. Invert to exact labels."""
    g=[frozenset(frozenset(p) for p in groups[k]) for k in order]
    @lru_cache(None)
    def none(paths):
        if frozenset() in paths:
            return 0
        if not paths:
            return 1
        count=Counter(x for p in paths for x in p)
        x=min(count,key=lambda v:(-count[v],v))
        zero=frozenset(p for p in paths if x not in p)
        one=frozenset(p-{x} for p in paths)
        return sum(none(h)<<(len(count)-1-len(frozenset().union(*h))) for h in (zero,one))
    atoms=len(frozenset().union(*frozenset().union(*g)))
    out={}
    for t in range(1<<len(g)):
        failed=frozenset().union(*(v for i,v in enumerate(g) if not (t>>i&1)))
        total=none(failed)<<(atoms-len(frozenset().union(*failed)))
        out[t]=total-sum(v for k,v in out.items() if k&t==k)
        assert out[t]>=0
    return atoms,{tuple(int(k>>i&1) for i in range(len(g))):v for k,v in out.items() if v}


def execute(tree,query):
    used=[]
    while isinstance(tree,list):
        k,no,yes=tree
        a=int(query(k))
        used.append([k,a])
        tree=yes if a else no
    return tree,used


def check(pop,p,kind):
    labels=pop['labels']
    n=len(labels)
    w=[1]*n if kind in ('uniform','flat') else pop['weights']
    cap=int(kind[3:]) if kind.startswith('cap') else n-1
    simple=kind in ('direct','flat')
    codes=[mask(j for j,b in enumerate(r) if b) for r in labels]
    raw={mask(i for i,l in enumerate(labels) if l[j]) for j in range(len(labels[0]))}
    def trace(t):
        nodes=[]
        def go(tree,xs):
            if type(tree) is int:
                assert xs=={tree}
                return
            k,a,b=tree
            yes={i for i in xs if k>>i&1}
            assert yes and yes!=xs
            nodes.append((k,yes,xs-yes))
            go(a,xs-yes)
            go(b,yes)
        go(t['tree'],set(range(n)))
        probes=dict(t['probes'])
        assert len(probes)==len(t['probes']) and set(probes)=={k for k,_,_ in nodes}
        for k,gens in probes.items():
            assert not simple or k in raw
            assert k==mask(i for i,v in enumerate(codes) if any(codes[j]&v==codes[j] for j in gens))
            assert not any(i!=j and codes[j]&codes[i]==codes[j] for i in gens for j in gens)
        for i in range(n):
            j,seq=execute(t['tree'],lambda k:k>>i&1)
            assert i==j and len(seq)==p['lengths'][i]
        return nodes
    nodes=trace(p)
    if 'shared' in p:
        t=p['shared']
        merged=trace(t)
        assert [v[1:] for v in nodes]==[v[1:] for v in merged]
        assert sorted(i for part in t['classes'] for i in part)==list(range(n-1))
        for part in t['classes']:
            assert len({merged[i][0] for i in part})==1
        # A pair witnessing x <= y with required answers 1,0 forbids sharing.
        def conflict(i,j):
            return any(codes[x]&codes[y]==codes[x] for x in nodes[i][1] for y in nodes[j][2])
        for i,j in combinations(t['clique'],2):
            assert conflict(i,j) or conflict(j,i)
        assert len(t['clique'])==len(t['classes'])==len(t['probes'])
    assert max(p['lengths'])==p['depth']<=cap
    assert p['mass']==sum(w) and p['loss']==sum(a*b for a,b in zip(w,p['lengths']))
    assert p['unrestricted']==binary(w,cap)<=p['loss']
    if simple:
        assert p['loss']==coordinate(labels,w)
    elif p['loss']>p['unrestricted']:
        assert cap==n-1
        return ordered_bound(labels,w,p['loss'])
    return []


def calls(r,v):
    qs=dict(r['scales'])
    y=targets(v)
    calls=[]
    for name in ('direct','cap','free'):
        p=r['plans'][name]
        i,trace=execute(p.get('shared',p)['tree'],lambda k:truth(4,qs[k])[v])
        assert tuple(r['population']['labels'][i])==y and p['lengths'][i]==len(trace)
        calls.append([[qs[k],a] for k,a in trace])
    return calls


def price(report):
    a=report['research']
    pop=a['population']
    bits,calc=law(a['groups'],pop['order'])
    assert bits==pop['atoms']==51 and calc==dict(zip(map(tuple,pop['labels']),pop['weights']))
    out={k:check(pop,v,k) for k,v in a['plans'].items()}
    x=report['interior']
    out['interior']=check(x['data'],x['plan'],'free')
    rows={r['u']:r for r in report['cases']}
    counts=Counter()
    nstates=0
    for u,r in rows.items():
        p=r['population']
        for kind,v in r['plans'].items():
            check(p,v,'cap3' if kind=='cap' else kind)
        freq=Counter()
        scales=dict(r['scales'])
        assert p['order']==['1','2','3'] and set(scales.values())=={1,2,3,5,6}
        for k,q in scales.items():
            assert k==mask(i for i,(x,y,z) in enumerate(p['labels']) if {1:x,2:y,3:z,5:y*z,6:y|z}[q])
        for v in subsets(u):
            nstates+=1
            freq[targets(v)]+=1
            reads=calls(r,v)
            for name,trace in zip(('direct','cap','free'),reads):
                counts[name]+=len(trace)*r['size']
        assert freq=={tuple(l):w<<(u.bit_count()-p['atoms']) for l,w in zip(p['labels'],p['weights'])}
        counts['states']+=sum(freq.values())*r['size']
    counts.update(three=3*counts['states'],lower=counts['free'],bounded=counts['cap'])
    assert counts==report['counts']
    return dict(trees=out,states=nstates,totals=counts),rows


def fresh(rows):
    physical=read('prefix-grid')
    catalog,_,_=classify(read('decode')['cases'])
    assert Counter(r['u'] for r in catalog.values())=={u:p['size'] for u,p in rows.items()}
    totals=grid(catalog,read('prefix-plan')['grid'],physical)
    out={}
    for name,r in physical.items():
        c=Counter()
        assert len(r['records'])==len(r['calls'])==len(r['prior'])
        for record,trace,estimate in zip(r['records'],r['calls'],r['prior']):
            u,s=record[3:5]
            item=rows[u]
            assert trace==calls(item,s)
            assert estimate==[item['population']['atoms']]+[
                item['plans'][k]['loss'] for k in ('direct','cap','free')]
            a,b,d=map(len,trace)
            c.update(direct=a,cap=b,free=d,wins=int(d<a),ties=int(a==d),losses=int(d>a))
        assert c==r['paid']
        out[name]=dict(counts=totals[name],paid=c)
    return out


if __name__=='__main__':
    result,rows=price(read('prefix'))
    print(result,flush=True)
    result['grid']=fresh(rows)
    print(result['grid'],flush=True)
    save('prefix-check',result)
