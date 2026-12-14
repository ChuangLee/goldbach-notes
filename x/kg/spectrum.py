"""A scalable family of binary observations, total 2 and first margins all 1.
Each allowed word has one or more seats. At scale q seats and reports both
multiply by q. The least q and the entire semigroup are experimental outputs.
"""
from functools import reduce
from math import gcd
from itertools import combinations


def pop(x):
    return bin(x).count('1')


def frame(d):
    if type(d)!=int or not 2<=d<=512:
        raise ValueError('expected 2..512 coordinates')
    return [(1<<d)-1-(1<<i) for i in range(d)]


def create(generators):
    if (not isinstance(generators,list) or not generators or
            not all(type(g) is int and 1<=g<=511 for g in generators)):
        raise ValueError('expected nonempty positive small generators')
    g=sorted(set(generators))
    d=g[-1]+1
    return analyze(d,[0]+frame(d)+[(1<<t)-1 for t in g[:-1]])


def analyze(d,words):
    core=frame(d)
    live=set(words)
    if not all(type(w) is int and 0<=w<1<<d for w in live):
        raise ValueError('word outside the cube')
    if not live.issuperset([0,*core]):
        raise ValueError('missing corner or a deletion witness')
    extra=sorted(live-set(core)-{0})
    j=next((j for j in range(d) if not any(x>>j&1 for x in extra)),None)
    if j is None:
        raise ValueError('need a common missing coordinate')
    # For y_i copies of each extra, sum(c)-q = c_j >= 0, where c_i
    # counts copies of the word with its unique zero at i.
    gens=sorted({d-1}|{pop(x) for x in extra})
    return dict(d=d,words=sorted(live),extra=extra,coordinate=j,generators=gens,
                least=gens[0],gcd=reduce(gcd,gens),drop=[[0,h] for h in core])


def witness(s,q):
    """Construct a scaled integral realization or None. No knapsack optimizer."""
    if type(q)!=int or not 1<=q<=100000:
        raise ValueError('positive scale up to 100000')
    d=s['d']
    prev=[0]+[-1]*q
    for j in range(1,q+1):
        prev[j]=next((g for g in s['generators'] if g<=j and prev[j-g]>=0),-1)
    if prev[q]<0:
        return None
    mult={g:0 for g in s['generators']}
    k=q
    while k:
        mult[prev[k]]+=1
        k-=prev[k]
    r=mult.pop(d-1)
    extras={next(y for y in s['extra'] if pop(y)==g):n for g,n in mult.items() if n}
    counts=[r+sum(n for y,n in extras.items() if y>>i&1) for i in range(d)]
    zero=2*q-sum(counts)-sum(extras.values())
    out=[[x,n] for x,n in [(0,zero),*zip(frame(d),counts),*extras.items()] if n]
    if not valid(s,q,out):
        raise ValueError('incorrect scale witness')
    return out


def valid(s,q,pairs):
    alloc=dict(pairs)
    return (len(alloc)==len(pairs) and set(alloc)<=set(s['words']) and
            all(type(v) is int and 0<=v<=q for v in alloc.values()) and
            sum(alloc.values())==2*q and
            all(sum(v for x,v in pairs if x>>j&1)==q for j in range(s['d'])))


def recover(d,words):
    """Try a translation at every word. No order of bit names is privileged."""
    live=set(words)
    for origin in sorted(live):
        try:
            return dict(analyze(d,[u^origin for u in live]),origin=origin)
        except ValueError:
            continue


def six(words):
    """Select by lower data alone. A 6-circuit in a 4-flat plus one outsider."""
    words=sorted(set(words))
    if len(words)!=7:
        return
    from operator import xor
    z=reduce(xor,words)
    if z not in words:
        return
    c=sorted(set(words)-{z})
    diffs={a^b for a,b in combinations(c,2)}
    if len(diffs)==15 and (z^c[0]) not in diffs:
        return c,z


def affine(c,z):
    """Return the complete truth table of the unique affine map for this order."""
    src=[v^c[0] for v in c[1:-1]]+[z^c[0]]
    dst=frame(5)[:4]+[7]
    loc={c[0]:0}
    for a,b in zip(src,dst):
        loc.update({x^a:y^b for x,y in loc.items()})
    if set(loc)!=set(range(32)) or len(set(loc.values()))!=32 or loc[c[5]]!=frame(5)[4]:
        raise ValueError('not the required affine circuit')
    return [loc[i] for i in range(32)]


def align(c,z,dx):
    """Which of 6! maps can send this nonzero address difference to 11111?
    Opposite words differ by z XOR the images of the origin and last two stars.
    """
    for u,v,w in combinations(c,3):
        if z^u^v^w==dx:
            return [u]+[a for a in c if a not in (u,v,w)]+[v,w]


def twins(m):
    """Two support families with the same unbounded spectrum <m-1,m>.
    At the critical scale m the two unique fills have peaks m-1 and 1.
    """
    if type(m)!=int or not 3<=m<=128:
        raise ValueError('expected parameter 3..128')
    d=2*m-1
    lo,hi=(1<<(m-1))-1,(1<<m)-1
    stars=frame(d)
    S=analyze(d,[0,*stars,lo,hi])
    arcs=[sum(1<<((i+j)%d) for j in range(m)) for i in range(d)]
    # Arcs starting at zero and d-m+1 intersect exactly at bit zero.
    drop=[[arcs[i],arcs[(i-m+1)%d]] for i in range(d)]
    C=dict(d=d,words=sorted([0,1,2,*arcs]),drop=drop,generators=[m-1,m])
    low=[[v,1] for v in [1,*[a for a in arcs if a not in drop[0]]]]
    high=[[v,1] for v in [0,*arcs]]
    for branch,w1,w2 in [(S,witness(S,m-1),witness(S,m)),(C,low,high)]:
        if not valid(branch,m-1,w1) or not valid(branch,m,w2):
            raise ValueError('failed two-generator identity')
        if any(a^b!=stars[j] for j,(a,b) in enumerate(branch['drop'])):
            raise ValueError('failed deletion witness')
        branch.update(small=w1,critical=w2,peak=max(c for x,c in w2))
    return dict(m=m,d=d,star=S,cycle=C)


def split8(words):
    """Describe eight words by their affine 4-relations over F2."""
    from operator import xor
    if len(words)!=8 or len(set(words))!=8:
        return
    rel=[set(t) for t in combinations(sorted(words),4) if not reduce(xor,t)]
    if len(rel)!=2:
        return
    a,b=rel
    if len(a & b)!=1:
        return
    return [next(iter(a & b)),next(iter(set(words)-(a | b))),sorted(a-b),sorted(b-a)]


def arrange(profile,dx):
    shared,outer,a,b=profile
    for u in a:
        v=shared^outer^u^dx
        if v in b:
            return [shared,outer,u,*[z for z in a if z!=u],v,*[z for z in b if z!=v]]


def transport(src,dst):
    """Extend paired word images to a full five-bit affine map, or reject."""
    if len(src)!=len(dst) or not src:
        raise ValueError('expected nonempty paired inputs')
    a,b=src[0],dst[0]
    loc={a:b}
    for u,v in zip(src,dst):
        if u in loc:
            if loc[u]!=v:
                raise ValueError('affine relation broken')
        else:
            loc.update({x^u^a:y^v^b for x,y in loc.items()})
    if set(loc)!=set(range(32)) or set(loc.values())!=set(range(32)):
        raise ValueError('expected an affine basis on both sides')
    return [loc[j] for j in range(32)]
