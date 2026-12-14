"""When are pairs of unique sink orientations optimal? Enumerate even cancelled pairs."""
from collections import Counter
from fractions import Fraction
from itertools import combinations, permutations, product
import json
import sys

from exact import HERE, basis, values, verify, solve
from support_price import flags, support


def uso(p):
    return all((x^v)&(p[x]^p[v]) for x,v in combinations(range(len(p)),2))


def rank(rows):
    # Rank over Q. Primitive dependencies with one-dimensional kernel are circuits.
    pivots = {}
    for r in rows:
        a = list(map(Fraction,r))
        for i in range(len(a)):
            if a[i]:
                if i not in pivots:
                    pivots[i] = [v/a[i] for v in a]
                    break
                a = [v-a[i]*b for v,b in zip(a,pivots[i])]
    return len(pivots)


def four():
    data = json.loads((HERE/'price.json').read_text())
    certs = json.loads((HERE/'exact.json').read_text())['certs']
    sizes = Counter()
    for r in data['data']:
        if r['exact']:
            p = list(range(16))
            for x,y in r['matching']:
                p[x],p[y] = y,x
        else:
            c = certs[str(r['N'])]
            assert all(32*abs(w)==c['den'] and (w>0 or x+y==15) for x,y,w in c['atoms'])
            p = [y for x,y,w in sorted(c['atoms']) if w>0]
            assert len(p)==16 and len(c['atoms'])==32
        assert uso(p)
        sizes[sum(bin(x^y).count('1') for x,y in enumerate(p))//2] += 1
    return sizes


def pairs():
    table = []
    for p in permutations(range(8)):
        if uso(p):
            mask = sum(1<<(8*x+y) for x,y in enumerate(p))
            g = sum(bin(x&y).count('1') for x,y in enumerate(p))
            table.append((mask,g,p))
    return table


def compare(table,words):
    bad = sum(1<<(8*x+y) for x,y in product(range(8),repeat=2) if (x,y) not in words)
    # Even allow missing atoms as long as cancelled in the difference.
    raw = max(s for e,s,p in table if not e&bad)
    best = (Fraction(0),False,None,None)
    for e,s,p in table:
        for f,t,q in table:
            if s<=t or (e^f)&bad:
                continue
            diff = (s-t)*best[0].denominator-best[0].numerator*bin(e^f).count('1')
            feasible = not (e|f)&bad
            if diff>0 or (diff==0 and feasible and not best[1]):
                best = Fraction(s-t,bin(e^f).count('1')),feasible,p,q
    return dict(antipode=str(Fraction(raw,16)) if not any((x,7-x) not in words for x in range(8)) else None,
                pair=str(best[0]),both_feasible=best[1],witness=best[2:])


def main(search=False):
    old = {} if search else json.loads((HERE/'orient.json').read_text())['three']
    table = pairs()
    data = {}
    for n in [132272,32768]:
        words,count = support(flags(n),n,3,210)
        c = solve(words,3) if search else old[str(n)]['cert']
        price = verify(c,words,3)
        pair = compare(table,words)
        assert Fraction(pair['pair'])<=price
        rows = c['atoms']
        assert all(abs(w)==1 for x,y,w in rows) and len(set((x,y) for x,y,w in rows))==len(rows)
        r = rank([values(x,y,basis(3)) for x,y,w in rows])
        assert r==len(rows)-1
        starts = [[words[x,y] for x,y,w in rows if w==s] for s in (1,-1)]
        data[str(n)] = dict(support=len(words),starts=count,**pair,exact=str(price),rank=r,
                            groups=starts,cert=c)
    return dict(four_flips=four(),uso3=len(table),three=data)


if __name__=='__main__':
    print(json.dumps(main('--search' in sys.argv),separators=(',',':')))
