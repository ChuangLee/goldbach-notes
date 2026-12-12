from random import Random
from atlas import ADDRESSES, tokens, residual, search

PROGRAMS = [p for k,p in sorted((ADDRESSES[c],p) for c,p in tokens())]
ORDER = 4095


def atoms(n):
    rows=[search.raw_tape(n,[gene]) for gene in search.BANK]
    return [sum(x<<i for i,x in enumerate(q)) for q in zip(*rows)]


def maps(source,n=ORDER):
    start={k:bytearray((k&x).bit_count()&1 for x in source) for k in range(1,16)}
    edges={g:list(search.events(n,*g)) for g in {tuple(p[:2]) for p in PROGRAMS}}
    lo,hi=[],[]
    for e,j,op,m in PROGRAMS:
        f = search.TABLES[op]
        t = start[m]
        a,b=bytearray(n+1),bytearray([1])*(n+1)
        for src,dst in edges[e,j]:
            x=t[src]
            a[dst]=f[2*a[dst]+x]
            b[dst]=f[2*b[dst]+x]
        lo.append(search.bits(a));hi.append(search.bits(b))
    return lo,hi


def evaluate(target, tr):
    start={k:search.bits(bytearray((k&x).bit_count()&1 for x in target)) for k in range(1,16)}
    return [a ^ ((a^b)&start[p[-1]]) for p,a,b in zip(PROGRAMS,*tr)]




def synthetics(model, n=ORDER, trials=5):
    raw = atoms(n)
    rng = Random(8)
    synt = [0]*len(PROGRAMS)
    for _ in range(trials):
        tar = rng.choices(sorted(set(raw)),k=n+1)
        values = evaluate(tar,maps(tar,n))
        synt = [(x<<((n-1)//2))|y for x,y in zip(synt,residual(values,model))]
    return synt
