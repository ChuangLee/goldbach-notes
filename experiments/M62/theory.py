"""Generate the raw and reduced M61 scores, and the exact left-weight cones."""
from collections import defaultdict
from itertools import combinations
from pathlib import Path
import json
import sys
HERE = Path(__file__).resolve().parent
sys.path.insert(0,str(HERE.parents[1]/'x/kg'))
import weigh


def score(n,raw=False):
    terms = [[k,[i],[i+j]] for k,j in [(-1,1),(-4,2),(-1,3),(4,4)] for i in range(n-j)]
    terms += [[-8,[i,t],[i+2,t+2]] for i,t in combinations(range(n-2),2)]
    spec = dict(n=n,terms=terms)
    bit,_,poly = weigh.parse(spec)
    if not raw:
        poly = weigh.reduce_pairs(poly)
    return dict(n=n,terms=weigh.coefficients(poly,bit))


def first(v):
    pos = v.find('1')
    return len(v) if pos<0 else pos


def parts(s):
    out = weigh.solve(s)
    groups = []
    for r in out['rays']:
        assert set(r['states'].values())=={1}
        groups.append(sorted(r['states']))
    return sorted(groups),sum(len(x['states']) for x in out['blocked'])


def classify():
    out = []
    for n in range(1,11):
        groups,blocked = parts(score(n))
        expected = defaultdict(list)
        for v in range(1<<n):
            v = format(v,'0%db'%n)
            expected[first(v)].append(v)
        assert not blocked and groups==sorted(expected.values())
        raw,dead = parts(score(n,True))
        assert raw==sorted(g for j,g in expected.items() if j>=n-4)
        assert dead==max(0,(1<<n)-16)
        out.append(dict(n=n,classes=[len(g) for g in groups],raw_classes=[len(g) for g in raw],
                        raw_zero=dead))
    return out


if __name__=='__main__':
    print(json.dumps(classify(),separators=(',',':')))
