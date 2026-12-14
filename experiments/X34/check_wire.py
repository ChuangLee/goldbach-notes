"""Check all physical sites, possible K, messages and answers independently.
The only imported experiment is the standard-library verifier's integer sieve.
"""
from collections import Counter,defaultdict
from functools import lru_cache
from hashlib import sha256
from itertools import combinations
from math import comb
import json

from verify import read,save,sample,HERE

CACHE=HERE.parents[1]/'x/kg/.cache'
CHECK=Counter()
TWO=tuple(combinations(range(8),2))
FOUR=tuple(combinations(range(8),4))
COLS=tuple(1<<j for j in range(32))


def mask(xs):
    if len(xs)!=8 or len(set(xs))!=8:
        return
    rel=[set((a,b,c,d)) for a,b,c,d in FOUR if xs[a]^xs[b]^xs[c]^xs[d]==0]
    if len(rel)!=2 or len(rel[0]&rel[1])!=1:
        return
    return 0xfffffffe-sum(COLS[y] for y in {xs[i]^xs[j] for i,j in TWO})


@lru_cache(None)
def domains(block):
    # Direct search over all eight-subsets, no affine model.
    pool=sorted(set(block))
    count=0
    distinct=set()
    for xs in combinations(pool,8):
        span=0
        for i,j in TWO:
            span|=COLS[xs[i]^xs[j]]
        if span.bit_count()!=22:
            # This filter is only a speedup. Two 4-relations meeting at one
            # point create six disjoint repeated pairs of differences.
            continue
        v=mask(xs)
        if v:
            count+=1
            distinct.add(v)
    CHECK.update(subsets=comb(len(pool),8),valid=count,columns=len(distinct))
    assert distinct
    return count,sorted(distinct)


def lengths(values,weights):
    groups=defaultdict(list)
    for i,v in enumerate(values):
        groups[v].append(i)
    work=[(sum(weights[j] for j in g),min(g),g) for g in groups.values()]
    ans=[0]*len(values)
    while len(work)>1:
        work.sort(reverse=True)
        a,i,x=work.pop()
        b,j,y=work.pop()
        for k in x+y:
            ans[k]+=1
        work.append((a+b,min(i,j),x+y))
    assert sum(1<<(max(ans)-ans[g[0]]) for g in groups.values())==1<<max(ans)
    return ans


@lru_cache(None)
def scheme(block):
    count,cols=domains(tuple(sorted(set(block))))
    weights=Counter(u^v for u,v in combinations(block,2))
    diff=sorted(weights)
    w=[weights[j] for j in diff]
    flags=[bytes(bool(m&COLS[d]) for m in cols) for d in diff]
    names=[d if any(f) else None for d,f in zip(diff,flags)]
    pair=[]
    action=[]
    for labels,nop in [(diff,None),(flags,bytes(len(cols))),(names,None)]:
        pair.append(dict(zip(diff,lengths(labels,w))))
        mass=w+[(1<<len(block))-sum(w)]
        action.append(dict(zip(diff+[None],lengths(labels+[nop],mass))))
    allowed={v for v in names if v is not None}
    good=[(i,j) for i,j in combinations(range(len(block)),2) if block[i]^block[j] in allowed]
    CHECK.update(designs=1,letters=len(diff),pairs=sum(w),assignments=1<<len(block))
    return count,cols,good,pair,action


def earliest(candidates,bits,order):
    # Each good edge labels exactly one bit vector. Every other vector fails.
    # Find the last first-mismatch among the candidate vectors.
    last=0
    for i,j in candidates:
        for k,p in enumerate(order,1):
            if bits[p]!=(p==i or p==j):
                last=max(k,last)
                break
        else:
            return len(bits),[i,j]
    return last,[]


def evaluate(E,n,plans):
    g=tuple(sum(1<<j for j in range(n) if (min(i,j),max(i,j)) in E) for i in range(n))
    loss,path=plans[g]
    assert sorted(path)==list(range(n))
    # Integrate over the all-zero prefix, the first and the second marks.
    # No closed form for the cost of the one-mark state is used here.
    cost=0
    still=set(E)
    for i,v in enumerate(path):
        if not still:
            break
        cost+=1<<(n-i)
        adj={a^b^v for a,b in still if v in (a,b)}
        still={e for e in still if v not in e}
        tail=sorted(path[i+1:],key=lambda j:(j in adj,j))
        for ix,y in enumerate(tail):
            if not adj:
                break
            k=n-i-ix-1
            cost+=1<<k
            if y in adj:
                adj.remove(y)
                cost+=sum(1<<j for j in range(1,k))
    assert cost==loss
    return path


def reorder(E,bits,path):
    for k,v in enumerate(path):
        if bits[v]:
            adj={a^b^v for a,b in E if v in (a,b)}
            return path[:k+1]+sorted(path[k+1:],key=lambda j:(j in adj,j))
    return path


def trial(n,i,sites,free,bits,plans):
    block=tuple(x//2%32 for x in sites)
    k=len(block)
    safe=mask(free)
    count,cols,E,pair,action=scheme(block)
    assert safe in cols
    ordered=list(range(k))
    path=evaluate(E,k,plans)
    selected=[j for j,x in enumerate(bits) if x]
    diff=block[selected[0]]^block[selected[1]] if len(selected)==2 else None
    full=list(combinations(ordered,2))
    e=[(a,b) for a,b in full if block[a]!=block[b]]
    h=[(a,b) for a,b in full if safe&COLS[block[a]^block[b]]]
    third=selected[2]+1 if len(selected)>=3 else k
    early=earliest(full,bits,ordered)[0]
    raw=earliest(e,bits,ordered)[0]
    q,hit=earliest(E,bits,ordered)
    p,positive=earliest(h,bits,ordered)
    t,hit1=earliest(E,bits,reorder(E,bits,ordered))
    o,hit2=earliest(E,bits,reorder(E,bits,path))
    assert hit==hit1==hit2 and (not positive or positive==hit)
    if positive:
        assert not all(block[v] in free for v in selected)
    trial=[n,i,diff,diff if hit else None,int(bool(positive)),third,early,raw,q,p,t,o,
           None if diff is None else [b[diff] for b in pair],[b[diff] for b in action]]
    return trial,count,len(cols)


def verify():
    p,d=read('wire-plan'),read('wire')
    assert sha256((HERE/'wire-plan.json').read_bytes()).hexdigest()==d['plan']
    plans={tuple(g):(loss,path) for g,loss,path in json.loads((CACHE/'X34-wire-plans.json').read_text())}
    assert len(plans)==d['graphs']
    grid=[(1<<pwr)+h for pwr in p['bases'] for h in p['offsets']]
    totals={mode:Counter() for mode in ['real','rotation']}
    for j,n in enumerate(grid):
        isp,x,rot=sample(n,p['k'])
        blocks=defaultdict(list)
        for v in x:
            blocks[v//p['tile']].append(v)
        for mode,tot in totals.items():
            trials=[]
            for i,s in blocks.items():
                free=[v//2%32 for v in s if not isp[v]]
                if not mask(free):
                    continue
                bits=[isp[n-(v if mode=='real' else rot[v])] for v in s]
                tr,count,cols=trial(n,i,s,free,bits,plans)
                trials.append(tr)
                tot.update(templates=count,columns=cols,third=tr[5],any_two=tr[6],raw_nonzero=tr[7],
                           ordered=tr[8],private=tr[9],threshold=tr[10],optimal=tr[11],sites=len(bits),
                           total_bits=len(bits).bit_length(),two=int(tr[2] is not None),positive=tr[4])
                for kind,lengths_ in zip(['pair','action'],tr[-2:]):
                    if lengths_ is not None:
                        for name,a in zip(['raw','flag','map'],lengths_):
                            tot[kind+'.'+name+'.prefix']+=a
            digest=sha256(json.dumps(trials,separators=(',',':')).encode()).hexdigest()
            assert d[mode]['runs'][j]==[n,len(trials),sum(r[4] for r in trials),digest],(n,mode)
            tot.update(tiles=len(blocks),selected=len(trials),lower_sites=len(x))
    for mode,tot in totals.items():
        for k,v in tot.items():
            assert d[mode]['total'][k]==v,(mode,k)
    assert CHECK['designs']==d['designs']
    return dict(check=dict(CHECK),inputs=totals,graphs=len(plans),sums=len(grid),mismatches=0)


if __name__=='__main__':
    if not __debug__:
        raise SystemExit('enable assertions')
    out=verify()
    print(out)
    save('wire-check',out)
