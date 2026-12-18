"""True finite inputs for ROWS and NOFIRST.  Python 3 standard library."""
from itertools import combinations
from math import isqrt
import json


def sieve(limit):
    flag = bytearray(b'\1') * (limit+1)
    flag[0:2] = b'\0\0'
    for p in range(2, isqrt(limit)+1):
        if flag[p]:
            flag[p*p::p] = b'\0' * ((limit-p*p)//p+1)
    return flag


P = sieve(4_000_000)


def windows(H, radius, size):
    assert all(v % 2 for v in H)
    assert len({b-a for a,b in combinations(H,2)}) == len(H)*(len(H)-1)//2
    assert len(H) < 5 and all(v%3==0 for v in H)
    bits = range(1<<len(H))
    templates = {m: [v for i,v in enumerate(H) if m&(1<<i)] for m in bits}
    def entries(t,active):
        return [v for v in active if t>v+1 and P[t-v]]
    # Register exactly one interval for each edge of the complete graph.
    ts = []
    for a,b in combinations(H,2):
        t = 2*max(H) if not ts else ts[-1][2]+2*radius+2
        while not (entries(t,H)==[a,b] and
                   all(len(entries(t+s,H))<=1 for s in range(-radius,radius+1,2) if s)):
            t += 2
        ts.append([a,b,t])
    # Pick common even centers for all possible subsets of the positive positions.
    # A finite search radius L only certifies t-p in [-L,L] in this run.
    L = max(H)
    rows = {tuple(active):m for m,active in templates.items()}
    active_centers = {}
    for n in range(2*size, len(P)-size, 2):
        v = tuple(d for d in range(-L,L+1,2) if P[n+d])
        if v in rows:
            active_centers[rows.pop(v)] = n
            if not rows:
                break
    assert not rows
    # Compare one cycle and a path with the same full table of centers.
    graphs = [[0,1,3], [0,1,2]]
    results=[]
    for keep in graphs:
        assert len(set(keep))==len(keep) and max(keep)<len(ts)
        selected = {ts[i][2] for i in keep}
        inspected = [t for t in range(2,size+1,2) if len(entries(t,H))<2 or t in selected]
        choices=[]
        for mask,n in sorted(active_centers.items()):
            # Reconstruct each allowed partner solely from q and primes,
            # including unlisted slots in the whole [-L,L] window.
            assert [v for v in range(-L,L+1,2) if P[n+v]] == templates[mask]
            multi = {}
            for t in inspected:
                true = [v for v in range(-L,L+1,2) if t-v>=2 and P[n+v] and P[t-v]]
                assert true==entries(t,templates[mask])
                if len(true)>=2:
                    multi[t]=true
            pred = {t:[a,b] for a,b,t in ts if t in selected
                    and a in templates[mask] and b in templates[mask]}
            assert multi==pred
            choices.append([mask,sorted(multi)])
        results.append(dict(row_ids=keep,kept=len(inspected),multis=choices))
    assert ts[-1][2]+radius<=size
    return dict(H=H, window=L, interval_radius=radius, last_row=size, edges=ts,
                centers=[active_centers[j] for j in bits], checks=results)


def shifts(p,q):
    assert P[p] and P[q] and p<q
    return [d for d in range(1,p-1) if P[p-d] and P[q+d]]


def pair(d):
    # Forbid the use of d on the old column first. Then swap it back in.
    for v in range(31,10000,2):
        if not (P[v] and P[v+d]):
            continue
        for u in range(7,min(v,101),2):
            if not (u>d+2 and P[u] and P[u-d]) or shifts(u,v)!=[d]:
                continue
            lefts = [p for p in range(3,u,2) if P[p] and not shifts(p,u) and not shifts(p,v)]
            changed = [p for p in range(d+3,u,2) if P[p] and P[p-d]]
            if lefts and changed:
                left, common = lefts[-1],changed[0]
                clash = shifts(common,v)
                assert d in clash
                return dict(d=d,original=[left,u,v],changed=[common,u,v],
                            old=[shifts(left,u),shifts(left,v),shifts(u,v)],
                            crossed=[shifts(common,u),clash,shifts(u,v)],
                            same_prime=v+d,old_summand=common-d,
                            equal_sums=[common+v, common-d+(v+d)])
    raise ValueError(d)


if __name__ == '__main__':
    print(json.dumps(dict(rows=[windows([3,9,27,39],4,1800),windows([3,15,33,39],8,12000)],
                          moves=[pair(d) for d in [2,4,6,10,12]]),
                     ensure_ascii=False,indent=2))
