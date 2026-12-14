"""Two fixed, edge-disjoint spanning trees. Select on abstract words only."""
from collections import Counter
from itertools import product
from random import Random
import json
import numpy as np
from blind import sets
from probes import cross

TREES = (((0,3),(0,5),(1,5),(2,3),(2,4),(3,6)),
         ((0,1),(0,4),(0,6),(1,2),(1,3),(2,5)))
TARGET = (2,2)


def pair(w,trees=TREES):
    # 0=P, 1=left composite only, 2=right composite only, 3=both composite.
    return tuple(sum(w[i] and w[j] and w[i]!=w[j] for i,j in tree)%4 for tree in trees)


def counts(w):
    return sum(x&1 for x in w),sum(x>>1 for x in w)


def select(groups):
    # Replay the first successful abstract draw; the arithmetic trial only uses TREES.
    rng = Random(7)
    def tree():
        v = rng.sample(range(7),7)
        return tuple(sorted(tuple(sorted((a,rng.choice(v[:i+1])))) for i,a in enumerate(v[1:])))
    for j in range(1000):
        T = tree(),tree()
        if set(T[0])&set(T[1]):
            continue
        missing = set(product(range(4),repeat=2))-{pair(w,T) for w in groups[0]}
        if len(missing)!=1:
            continue
        goal = missing.pop()
        if any(pair(w,T)==goal for w in groups[1]+groups[3]):
            continue
        if any(pair(w,T)==goal for w in groups[2]):
            assert (T,goal)==(TREES,TARGET)
            return j
    raise AssertionError('no tree pair')


def enumerate_words():
    groups = [[] for _ in range(4)]
    free = Counter()
    goal = Counter()
    for w in product(range(4),repeat=7):
        if 0 not in w:
            free[pair(w)] += 1
        if pair(w)==TARGET:
            goal[(*counts(w),w.count(0))] += 1
        if counts(w)==(4,4):
            groups[w.count(0)].append(w)
    j = select(groups)
    grid = []
    for group in groups:
        c = Counter(map(pair,group))
        grid.append([[c[i,k] for k in range(4)] for i in range(4)])
    assert [g[2][2] for g in grid]==[0,0,78,0] and free[TARGET]==60
    assert sum(x>0 for row in grid[0] for x in row)==15
    witnesses = {}
    for a,b in product(range(4),repeat=2):
        matches = [w for w in groups[0] if (a*(pair(w)[0]-2)+b*(pair(w)[1]-2))%4==0]
        witnesses[str(a)+str(b)] = ''.join(map(str,matches[0]))
    def profile(keep):
        return [sum(c for (x,y,g),c in goal.items() if keep(x,y) and g==i) for i in range(8)]
    relax = dict(total=profile(lambda x,y:x+y==8),parity=profile(lambda x,y:x%2==y%2==0),
                 one=profile(lambda x,y:x==4),mod8=profile(lambda x,y:(x+4*y)%8==4),
                 mod12=profile(lambda x,y:(x+4*y)%12==8))
    # One linear aggregate of the margins, at the same target value as (4,4).
    def price(reject):
        for m in range(2,13):
            for a,b in product(range(m),repeat=2):
                if all((a*(x-4)+b*(y-4))%m for x,y,g in goal if reject(g)):
                    return [m,a,b]
    prices = [price(lambda g:g==0),price(lambda g:g!=2)]
    assert prices==[[8,1,4],[12,1,4]]
    return dict(trees=TREES,draw_zero_based=j,by_pairs=grid,free_no_pair_at_22=free[TARGET],
                scalar_imitation=witnesses,margins=relax,minimum_modulus_a_b=prices)


def trial(n):
    U,V,B,p = sets(n)
    rows = np.array(U[:len(U)//7*7]).reshape(-1,7)
    table = np.zeros((n//32,2),dtype=np.int64)
    table[np.asarray(U)-n//4,1] = 1
    table[np.asarray(B)-n//4,1] = 0
    table[np.asarray(V)-n//4,0] = 1
    flags = table[rows-n//4]
    totals = flags.sum(axis=1)
    eligible = (totals==4).all(axis=1)
    broad = (totals[:,0]+4*totals[:,1])%8==4
    sub = flags[broad]
    a,b = [sum(cross(sub[:,i],sub[:,j]) for i,j in tree)%4 for tree in TREES]
    hit = (a==2)&(b==2)
    any_indices = np.flatnonzero(broad)[hit]
    indices = any_indices[eligible[any_indices]]
    prime = np.frombuffer(p,dtype=np.uint8)
    actual = (prime[rows]&prime[n-rows]).sum(axis=1)
    assert np.all(actual[indices]==2)
    assert np.all(actual[any_indices]>0)
    extra = any_indices[~eligible[any_indices]]
    example = None
    if len(indices):
        r = rows[indices[0]].tolist()
        example = dict(rows=r,pairs=[[x,n-x] for x in r if p[x] and p[n-x]])
    return dict(N=n,blocks=len(rows),eligible=int(eligible.sum()),eligible_with_two=int((actual[eligible]==2).sum()),
                hits=indices.tolist(),forced=2*len(indices),example=example,
                mod8_eligible=int(broad.sum()),mod8_extra=extra.tolist(),
                mod8_extra_above_single=int((totals[extra].sum(axis=1)>=7).sum()))


if __name__=='__main__':
    out = enumerate_words()
    out['trials'] = [trial((1<<23)+2*j) for j in range(1,17)]
    print(json.dumps(out,separators=(',',':')))
