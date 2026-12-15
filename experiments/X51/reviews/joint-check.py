"""Witnesses for simultaneous flips of monotone tasks. Standard library only."""
from collections import Counter
from hashlib import sha256
from itertools import combinations, product
from math import comb, prod
from pathlib import Path
import json
import sys

HERE = Path(__file__).resolve().parent
sys.path.insert(0, str(HERE.parents[2] / "x" / "kg"))
import visibility


def sub(a, b):
    return a & b == a


def bits(a):
    while a:
        x = a & -a
        yield x
        a ^= x


def facets(rows):
    rows = set(rows)
    return tuple(sorted(x for x in rows if not any(x != y and sub(x,y) for y in rows)))


def minimize(terms):
    terms = set(terms)
    return tuple(sorted(x for x in terms if not any(x != y and sub(y,x) for y in terms)))


def capacity(d, w):
    return sum(sorted((comb(d,i) for i in range(min(w,d+1))),reverse=True)[:2])


def two_layers(F, t, w):
    r = len(F)
    if w == 1 and r != 1:
        raise ValueError("width one permits one facet")
    d = 0
    while capacity(d,w) < r:
        d += 1
    x = 1 << d
    if d:
        p = max(range(min(w-1,d)),key=lambda j:comb(d,j)+comb(d,j+1))
    else:
        p = 0
    codes = sorted((c for c in range(x) if c.bit_count() in (p,p+1)),
                   key=lambda c:(c.bit_count(),c))[:r]
    targets = []
    for v in bits((1<<t)-1):
        yes = {c for c,f in zip(codes,F) if f&v}
        blockers = {c for c in range(x) if c.bit_count()==p+2 or
                    (c.bit_count()==p+1 and c not in yes)}
        targets.append(minimize(blockers | {x|c for c in yes}))
    return d,targets


def single(F,t,reduce_width=False):
    d = len(F)-1
    cap = (1<<d)-1
    helper = 1<<d if reduce_width and d>=2 else 0
    x = 1 << (d+bool(helper))
    targets = []
    for v in bits((1<<t)-1):
        if not any(v&f for f in F):
            targets.append(())
            continue
        a = sum(1<<j for j,f in enumerate(F[:-1]) if not f&v)
        if F[-1]&v:
            targets.append((x | (helper if helper and a==cap else a),))
        else:
            targets.append(minimize([x|a,cap]+([helper] if helper else [])))
    return d+bool(helper),targets


def owners(F,t):
    # Assign a forbidden group to its least bit.
    live = 0
    for f in F:
        live |= f
    bad = minimize(c for c in range(1<<t) if sub(c,live) and not any(sub(c,f) for f in F))
    x = 1<<t
    targets = []
    for v in bits(x-1):
        targets.append(minimize([x|v]+[c^v for c in bad if c&-c==v]) if live&v else ())
    return (t,targets),max((c.bit_count() for c in bad),default=0)


def check(F, model, w, one=False):
    d,T = model
    x = 1<<d
    assert all(minimize(t)==tuple(t) for t in T)
    width = max((q.bit_count() for t in T for q in t),default=0)
    assert width<=w
    if one:
        for v,t in enumerate(T):
            assert sum(bool(q&x) for q in t)==int(any((1<<v)&f for f in F))
    def read(c):
        return sum(1<<i for i,t in enumerate(T) if any(sub(a,c) for a in t))
    assert facets(read(c|x)^read(c) for c in range(x))==tuple(sorted(F))
    return [d,width]


def narrow(F,t,k):
    # [r-1] is split into k parts. A bit indexed by W excludes exactly W.
    n = len(F)-1
    parts = [sum(1<<i for i in range(b,n,k)) for b in range(k)]
    labels = [s for a in parts for s in range(1,a+1) if sub(s,a)]
    buttons = {v:1<<i for i,v in enumerate(labels)}
    x = 1<<len(labels)
    # Common guard: selected damaged sets cover [r-1].
    blocking = [0]
    for v in bits((1<<n)-1):
        blocking = minimize(c|bit for c in blocking for w,bit in buttons.items() if w&v)
    assert max(map(int.bit_count,blocking))<=n
    targets = []
    for v in bits((1<<t)-1):
        if not any(v&f for f in F):
            targets.append(())
            continue
        missing = sum(1<<j for j,f in enumerate(F[:-1]) if not f&v)
        trigger = x | sum(buttons.get(a&missing,0) for a in parts)
        guards = () if F[-1]&v else blocking
        targets.append(minimize([trigger,*guards]))
        assert trigger in targets[-1] and trigger.bit_count()<=k+1
    return len(labels),targets


def narrow_tests():
    out = []
    for r in range(2,6):
        F = tuple(sum(1<<(a-1) for a in range(1,1<<r) if a>>i & 1) for i in range(r))
        for k in range(1,r):
            model = narrow(F,(1<<r)-1,k)
            d,T = model
            q,b = divmod(r-1,k)
            assert d==(k-b)*((1<<q)-1)+b*((1<<(q+1))-1)
            lower = r-1
            while sum(comb(lower,j) for j in range(k+1)) < 1<<(r-1):
                lower += 1
            assert d>=lower
            assert check(F,model,max(r-1,k+1),True)[0]==d
            if k in (1,r-1):
                assert d==lower
            out.append([r,k,lower,d])
    return out


def paley():
    r = 7
    full = (1<<r)-1
    out = {1<<i:sum(1<<((i+a)%r) for a in (1,2,4)) for i in range(r)}
    assert all(bool(out[i]&j)!=bool(out[j]&i) and (out[i]&out[j]).bit_count()==1
               for i,j in combinations(out,2))
    F = tuple(sum(1<<(s-1) for s in range(1,full+1) if s&v) for v in bits(full))
    T = []
    gamma = r
    for j in range(1,full+1):
        common = full
        for b in bits(j):
            common &= out[b]
        if not common:
            gamma = min(gamma,j.bit_count())
        a = full^(j|common)
        assert a.bit_count()<=4
        T.append(minimize([(1<<r)|a]+([] if j==full else [j])))
    assert gamma==3 and check(F,(r,T),6,True)==[7,6]
    return dict(out_masks=list(out.values()),gamma=gamma,trigger_limit=4,
                total_width=6,targets=len(T),contexts=1<<r,terms=T)


def complex_families(t):
    def extend(F, pool):
        if F:
            yield F
        for j,u in enumerate(pool):
            yield from extend(F+(u,),[v for v in pool[j+1:] if not sub(u,v)])
    yield from extend((),list(range(1<<t)))


def construction_tests():
    counts = []
    for t in range(5):
        num = 0
        for F in complex_families(t):
            r = len(F)
            check(F,single(F,t),r,True)
            check(F,single(F,t,True),max(2,r-1),True)
            mdl,h = owners(F,t)
            assert h<=r
            check(F,mdl,max(2,h-1),True)
            for w in range(1 if r==1 else 2,6):
                check(F,two_layers(F,t,w),w)
            num += 1
        counts.append(num)
    assert counts==[1,2,5,19,167]
    stress = []
    for r in range(2,10):
        F = tuple((1<<i) | ((((1<<r)-1)^(1<<i))<<r) for i in range(r))
        u = check(F,single(F,2*r),r,True)
        v = check(F,single(F,2*r,True),max(2,r-1),True)
        assert u==[r-1,r] and v[1]==max(2,r-1)
        stress.append(dict(r=r,dimension_first=u,width_first=v,
                           multi=[check(F,two_layers(F,2*r,w),w) for w in range(2,6)]))
    return dict(nonempty_complexes_by_ground_size=counts,private_and_complement=stress)


def extremal_tests():
    out = []
    for d in range(5):
        full = (1<<d)-1
        levels = [0]*(d+1)
        rigid = []
        def peeled(rows):
            return len(rows)<=1 or any(
                sum(not c&v for c in rows)==1 and peeled([c for c in rows if c&v])
                for v in bits(full))
        for size in range(1,full+2):
            for rows in combinations(range(full+1),size):
                if any(any(a!=b and sub(a,b) for a in rows)
                       and any(c!=b and sub(b,c) for c in rows) for b in rows):
                    continue
                k = max(c.bit_count() for c in rows)
                levels[k] = max(levels[k],size)
                if size>=d+1 and peeled(rows):
                    rigid.append(rows)
        maxima = [max(levels[:w]) for w in range(1,d+2)]
        assert maxima==[capacity(d,w) for w in range(1,d+2)]
        assert rigid==[tuple(sorted([full]+[full^v for v in bits(full)]))]
        out.append(dict(d=d,maxima=maxima,rigid=rigid[0]))
    return out


def tree_tests():
    path = HERE.parent/"visible-input.json"
    _,_,raw = visibility.proposals(json.loads(path.read_bytes()))
    rows = {k:[frozenset(s) for s in terms] for k,terms in raw.items() if terms}
    atoms = sorted({x for terms in rows.values() for s in terms for x in s})
    answer = {}
    widths = Counter()
    bad = {}
    pairs = 0
    unique = 0
    for x in atoms:
        tr = {k:[s-{x} for s in terms if x in s] for k,terms in rows.items()
              if any(x in s for s in terms)}
        guards = {k:[s for s in rows[k] if x not in s] for k in tr}
        def flips(k,C):
            return any(s<=C|{x} for s in rows[k]) and not any(s<=C for s in rows[k])
        def solve(group):
            for choice in product(*(tr[k] for k in group)):
                C = frozenset().union(*choice)
                if not any(s<=C for k in group for s in guards[k]):
                    assert all(flips(k,C) for k in group)
                    return sorted(C)
            return None
        widths[prod(map(len,tr.values()))] += 1
        one = [k for k in tr if len(tr[k])==1]
        if len(one)>=2:
            unique += 1
        assert solve(one) is not None
        pairs += comb(len(tr),2)
        witness = solve(tr)
        if witness is not None:
            answer[x] = witness
            continue
        groups = []
        for size in range(1,len(tr)+1):
            for g in combinations(tr,size):
                if any(set(a["group"])<=set(g) for a in groups):
                    continue
                if solve(g) is not None:
                    continue
                forced = frozenset().union(*(frozenset.intersection(*tr[k]) for k in g))
                hits = [[k,sorted(s)] for k in g for s in guards[k] if s<=forced]
                assert hits
                groups.append(dict(group=g,forced=sorted(forced),blockers=hits,
                                   proper=[solve([j for j in g if j!=k]) for k in g]))
        bad[x] = dict(targets=sorted(tr),minimal=groups)
    assert set(bad)=={"o:I7"}
    assert sorted(e["group"] for e in bad["o:I7"]["minimal"])==[
        ("CAP","G3_2","G3_6"),("G3_2","G3_6","R0")]
    return dict(snapshot_sha256=sha256(path.read_bytes()).hexdigest(),
                tasks=len(rows),atoms=len(atoms),products=dict(widths),pairs=pairs,
                single_groups_ge2=unique,exceptions=bad,complete=answer)


if __name__=="__main__":
    output = dict(paley=paley(),narrow=narrow_tests(),construct=construction_tests(),extremal=extremal_tests(),tree=tree_tests())
    path = Path(__file__).with_suffix(".json")
    raw = json.dumps(output,ensure_ascii=False,sort_keys=True,separators=(",",":"))+"\n"
    if "--check" in sys.argv:
        assert path.read_text()==raw
    else:
        path.write_text(raw)
    tree = output["tree"]
    print(output["construct"]["nonempty_complexes_by_ground_size"])
    print(output["extremal"])
    print({k:v for k,v in tree.items() if k!="complete"})
