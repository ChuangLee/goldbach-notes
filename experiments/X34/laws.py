"""Enumerate four sites up to relabeling and ask what separates their scale spectra."""
from collections import Counter
from itertools import combinations, combinations_with_replacement, permutations, product
from mine import HERE,write
import delta
import spectrum
import json

ALL=range(16)
DROP={15^(1<<i) for i in range(4)}


def family():
    # Pick no member, the low member or the high member of each opposite pair.
    for arm in product((-1,0,1),repeat=8):
        s=tuple(sorted(j if b==0 else j^15 for j,b in enumerate(arm) if b>=0))
        if DROP<={x^y for x,y in combinations(s,2)}:
            yield s


def centered(take,q):
    return all(sum(w>>j&1 for w in take)==q for j in range(4))


def fill(s,q):
    # Even the unlimited-capacity problem has the same answer at this target.
    return next((v for v in combinations_with_replacement(s,2*q) if centered(v,q)),None)


def project(s,k):
    masks=[sum(1<<j for j in js) for js in combinations(range(4),k)]
    return sorted(len({x&m for x in s}) for m in masks)


def canonical(s):
    # Send one present word to zero. This is forced by lexicographic minimality.
    return min(tuple(sorted(sum(((x^a)>>i&1)<<j for i,j in enumerate(p)) for x in s))
               for a in s for p in permutations(range(4)))


def face(s):
    """Exhibit a saturated two-column condition followed by a parity equation."""
    for i,j in combinations(range(4),2):
        m=(1<<i)+(1<<j)
        for p in [0,1<<i,1<<j,m]:
            if any(w&m==p for w in s):
                continue
            # With half the mass in each state on both columns, the opposite cell
            # has exactly the same mass and must also vanish at any scale.
            remain=[w for w in s if w&m!=(p^m)]
            for v in range(1,16):
                f=lambda x:spectrum.pop(x&v)%2
                if f(15) and len({f(w) for w in remain})==1:
                    return dict(mask=m,absent=p,forced_absent=p^m,left=remain,parity=v)


def signed(s):
    for a,b,c in combinations_with_replacement(s,3):
        for d in s:
            if all(sum(x>>j&1 for x in (a,b,c))-(d>>j&1)==1 for j in range(4)):
                return [a,b,c,d]


def reclassify():
    groups=Counter()
    for n,arm in [(file,side) for file in ('first','test') for side in ('real','rotation')]:
        rows=json.loads((HERE/(n+'.json')).read_text())[arm]
        if not rows['total']['four']:
            continue
        from tiles import run
        for r in rows['runs']:
            if r['four']:
                _,examples=run(r['n'],arm=='rotation')
                for t in examples:
                    if t['d']==4:
                        s=tuple(i for i,b in enumerate(t['capacity']) if b)
                        groups[arm,canonical(s)]+=1
    return groups


def four():
    half={s for s in combinations(ALL,4) if centered(s,2)}
    counts=Counter()
    for s in family():
        if any(set(x)<=set(s) for x in half):
            counts[canonical(s)]+=1
    data=reclassify()
    types=[]
    for s,n in sorted(counts.items()):
        assert signed(s) and fill(s,1) is None
        y=fill(s,2)
        z=fill(s,3)
        wall=face(s)
        assert y and bool(z)!=bool(wall)
        cols=[project(s,j) for j in range(1,4)]
        assert bool(z)==(min(cols[1])==4)
        types.append(dict(words=list(s),size=n,half=y,triple=z,wall=wall,signed=signed(s),cover=cols,
                          recognized=bool(spectrum.recover(4,s)),real=data['real',s],rotation=data['rotation',s]))
    # Teachers and hypotheses trade roles. Which single question distinguishes
    # the two spectra, and which observations can replace that question?
    names=['size','all deletions','halves','signed','degree-one','degree-two','degree-three']
    metrics=[[len(t['words']),1,1,1,*[min(p) for p in t['cover']]] for t in types]
    labels=[int(bool(t['triple'])) for t in types]
    contrasts=[(str(i)+'/'+str(j),[int(a!=b) for a,b in zip(metrics[i],metrics[j])])
               for i in range(len(types)) for j in range(i) if labels[i]!=labels[j]]
    learn=delta.separate([0]*len(names),contrasts)
    scales=[[int(fill(t['words'],q) is not None) for q in (1,2,3)] for t in types]
    result=delta.distinguish(scales)
    assert sum(t['size'] for t in types)==816 and sum(t['size'] for t in types if t['triple'])==384
    assert sum(t['real'] for t in types)==14 and sum(t['rotation'] for t in types)==3
    return dict(types=types,tests=result,names=names,readings=metrics,labels=labels,features=learn)


def independent(spec,q):
    # Recover the row counts without using the generator formula.
    d=spec['d']
    a=[(1,)+tuple(w>>j&1 for j in range(d)) for w in spec['words']]
    target=(2*q,)+(q,)*d
    # Split the support. Intersect sums of each side exactly.
    mid=len(a)//2
    def options(b):
        out={(0,)*(d+1)}
        for r in b:
            out={tuple(x+k*z for x,z in zip(s,r)) for s in out
                 for k in range(1+min([q]+[y-x for x,y,z in zip(s,target,r) if z]))}
        return out
    u=options(a[:mid])
    return any(tuple(y-x for y,x in zip(target,v)) in u for v in options(a[mid:]))


def mutation():
    counter=spectrum.create([2,5])
    assert spectrum.witness(counter,2) and not spectrum.witness(counter,3)
    s=counter['words']
    assert all(len({(x>>i&1,x>>j&1) for x in s})==4 for i,j in combinations(range(6),2))
    out=[]
    for g in [[2],[2,3],[3,4],[2,5],[4,5],[2,3,4],[2,4,5],[3,4,5],[1,3],[3,5]]:
        model=spectrum.create(g)
        row=[]
        for q in range(1,8):
            ok=independent(model,q)
            assert ok==bool(spectrum.witness(model,q))
            row.append(int(ok))
        out.append([g,row])
    return dict(trials=out,counterexample=counter)


if __name__=='__main__':
    data=dict(four=four(),change=mutation())
    print(data['four']['features'])
    print([(s['size'],s['real'],s['rotation'],bool(s['triple'])) for s in data['four']['types']])
    write('laws',data)
