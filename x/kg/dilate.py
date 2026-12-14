"""Generate changes of attainable aggregate reports under a resource dilation.
Columns and multiplicities are arbitrary integers and non-negative, respectively.
A witness at scale q is a rational filling of denominator dividing q.
"""
from collections import Counter, defaultdict
from itertools import combinations_with_replacement
from math import comb
import delta


def binary(d):
    if type(d)!=int or not 1<=d<=12:
        raise ValueError('expected 1..12 bits')
    return [[i>>j&1 for j in range(d)] for i in range(1<<d)]


def histogram(columns, total, scale=1, *, limit=300000):
    if any(type(x)!=int or x<1 for x in (scale,total)):
        raise ValueError('positive scale and total required')
    if (not columns or not columns[0] or any(len(r)!=len(columns[0]) or
            any(type(x)!=int for x in r) for r in columns)):
        raise ValueError('rectangular integer reports required')
    if total*scale>256 or comb(len(columns)+total*scale-1,total*scale)>limit:
        raise ValueError('dilation exceeds limit')
    out = defaultdict(dict)
    for take in combinations_with_replacement(range(len(columns)),total*scale):
        # Each site has unit capacity, including when other sites look identical.
        if any(a==b for a,b in zip(take,take[scale:])):
            continue
        counts = list(map(sum,zip(*(columns[i] for i in take))))
        if all(a%scale==0 for a in counts):
            y = tuple(a//scale for a in counts)
            out[y].setdefault(frozenset(take),list(take))
    return out


def compile_changes(columns, total, scale):
    direct = histogram(columns,total)
    lifted = histogram(columns,total,scale)
    records = []
    for y, supports in sorted(lifted.items()):
        rivals = direct.get(y,{})
        for box in delta.difference(supports, rivals,limit=20000):
            # Also compile which *reported coordinates* separate from all
            # integral fillings on maximal support. Minimal erasure witnesses
            # are valid on that support, not automatically on its subsets.
            off = set(box['off'])
            available = [(v,t) for t,plans in direct.items() for s,v in plans.items() if s.isdisjoint(off)]
            tests = delta.separate(y, available)
            if tests['collision'] is not None:
                raise ValueError('integer filling survived at the upper endpoint')
            records.append(dict(box, report=list(y), take=supports[frozenset(box['on'])],
                                reads=tests['choices']))
    return dict(sites=len(columns), total=total, scale=scale,
                direct_reports=len(direct), scaled_reports=len(lifted), intervals=records)


def scan(spec):
    return [compile_changes(binary(d),spec['total'],spec['scale']) for d in spec['widths']]


def check_interval(columns, model, row):
    """Check endpoints AND irredundancy without calling the dualization."""
    q,d = model['scale'],model['total']
    on,off = set(row['on']), set(row['off'])
    if on & off or not (on | off) <= set(range(len(columns))):
        return False
    def legal(take, scale):
        return (len(take)==d*scale and max(Counter(take).values())<=scale
                and list(map(sum,zip(*(columns[i] for i in take))))==[v*scale for v in row['report']])
    if not legal(row['take'],q) or set(row['take'])!=on:
        return False
    if any(set(t).isdisjoint(off) for t in histogram(columns,d).get(tuple(row['report']),{})):
        return False
    if any(set(t)<on for t in histogram(columns,d,q).get(tuple(row['report']),{})):
        return False
    return ({x for x,_ in row['release']}==off and
            all(set(t) & off == {x} and legal(t,1) for x,t in row['release']))
