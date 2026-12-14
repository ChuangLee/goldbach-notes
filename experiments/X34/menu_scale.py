"""All public alphabets. The menu of scale questions is itself a research object."""
from collections import Counter
from itertools import combinations
from functools import lru_cache

from mine import write,atlas
import balance
import delta
import logic
import terms


def bits(xs):
    return sum(1<<j for j in set(xs))


def members(mask):
    while mask:
        bit=mask&-mask
        yield bit.bit_length()-1
        mask-=bit


@lru_cache(None)
def family(d):
    src={q:logic.minimal(g) for q,g in balance.solve(d)['supports']}
    if d==4:
        src[5]=logic.cross([src[2],src[3]])
        src[6]=logic.minimal(src[2]+src[3])
    return src


def choose(menus):
    levels=sorted(menus)
    for n in range(len(levels)+1):
        for s in combinations(levels,n):
            yield s


def test(d,universe):
    # Restriction to a smaller universe sets all external variables to 0.
    # For minimal path sets this just discards, for cuts it intersects and minimizes.
    obj=family(d)
    paths={q:[s for s in f if bits(s)&universe==bits(s)] for q,f in obj.items()}
    cuts={q:[bits(s) for s in delta.blocker(g)] for q,g in paths.items()}
    demands=sorted({h for step in (1,2,3) for h in cuts.get(step,[]) if h})
    # Each chosen predicate contributes the union of its cuts contained in h.
    recipe={q:{h:union(b for b in g if b&h==b) for h in demands} for q,g in cuts.items()}
    minimal_ok=[]
    for subset in choose(obj):
        if any(set(p)<=set(subset) for p in minimal_ok):
            continue
        if all(union(recipe[q][h] for q in subset)==h for h in demands):
            minimal_ok.append(subset)
    one_ok=any(set(p)<={1} for p in minimal_ok)
    full=(1<<d)-1
    # Independent criterion for scale one by missing public opposites.
    holes=[(q,sorted(row),x) for q in (2,3) for row in paths.get(q,[]) for x in row
           if not universe>>(x^full)&1]
    assert one_ok==(not holes)
    failure=None
    if holes:
        q,p,x=min(holes)
        u=p.copy()
        u.remove(x)
        assert not any(t<=set(u) for t in paths[q])
        assert all(x not in t for t in paths[1])
        failure=[q,u,p,x]
    return dict(one=one_ok,menus=[list(a) for a in minimal_ok],failure=failure,
                cuts=[len(cuts[q]) for q in sorted(cuts)])


def union(values):
    out=0
    for v in values:
        out|=v
    return out


def symmetry(d):
    # Generators only. Every one preserves degree and feasibility.
    n=1<<d
    yield [i^1 for i in range(n)]
    for j in range(d-1):
        yield [(i^(3<<j)) if i>>j&3 in (1,2) else i for i in range(n)]


def orbits(d):
    n=1<<d
    maps=list(symmetry(d))
    for f in family(d).values():
        for m in maps:
            assert {frozenset(m[i] for i in row) for row in f}==set(f)
    seen=set()
    for u in range(1<<n):
        if u in seen:
            continue
        group=[u]
        seen.add(u)
        for a in group:
            xs=list(members(a))
            for m in maps:
                v=bits(m[i] for i in xs)
                if v not in seen:
                    group.append(v)
                    seen.add(v)
        yield sorted(group)


def batch(d):
    examples=[]
    by_size=Counter()
    ask=Counter()
    full=(1<<d)-1
    seen=[]
    for orbit in orbits(d):
        u=orbit[0]
        r=test(d,u)
        n=len(orbit)
        seen.extend(orbit)
        minimal=min(map(len,r['menus']))
        asks=tuple(tuple(a) for a in r['menus'])
        ask[asks]+=n
        paired=all(u>>(j^full)&1 for j in members(u))
        assert r['one'] or not paired
        by_size[u.bit_count(),paired,r['one'],minimal]+=n
        examples.append(dict(u=u,size=n,**r))
    assert sorted(seen)==list(range(1<<(1<<d)))
    count=Counter()
    for (n,paired,one,k),v in by_size.items():
        count.update(alphabets=v,closed=v*paired,unit_sufficient=v*one,
                     unit_insufficient=v*(not one))
        count['least_'+str(k)]+=v
    return dict(d=d,generators=balance.catalogue(d),representatives=examples,
                summary=count,sizes=[[*s,v] for s,v in sorted(by_size.items())],
                menus=[[[list(x) for x in a],v] for a,v in sorted(ask.items())],
                digest=terms.digest(seen))


if __name__=='__main__':
    result={}
    for d in (3,4):
        row=batch(d)
        result[str(d)]=row
        print(d,row['summary'],len(row['representatives']),row['menus'][:5],flush=True)
    write('scale-menu',result)
