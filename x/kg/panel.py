"""Separate a finite collection of predicted answers before reading the oracle.

A plain set cover suffices for an explicitly named reference world. Without
one, separate *every pair* of inequivalent worlds. The equivalence classes
are relative to the supplied questions. See X49.
"""
from functools import lru_cache, reduce
from itertools import combinations
from operator import or_
import json


def bits(mask):
    while mask:
        bit = mask & -mask
        yield bit.bit_length() - 1
        mask ^= bit


def cover(rows, targets, count, prices=None):
    """Smallest cover of active codes. First discard dominated targets."""
    if (type(count) is not int or count < 0 or len(rows) != len(targets) or
            any(type(x) is not int or x < 0 or x.bit_length() > count for x in rows)):
        raise ValueError('invalid cover dimensions')
    full = (1 << count) - 1
    if not full:
        return [], 0
    priced = prices is not None
    if not priced:
        prices = [0]*len(rows)
    if len(prices)!=len(rows) or any(type(p) is not int or p<0 for p in prices):
        raise ValueError('one nonnegative price per question required')
    unique = {}
    for n, row, p in zip(targets, rows, prices):
        if row and (row not in unique or p<unique[row][1]):
            unique[row] = n,p
    good = []
    for mask in sorted(unique, key=lambda v:(unique[v][1], -v.bit_count())):
        if not any(mask & old == mask for old in good):
            good.append(mask)
    def cost(answer):
        return len(answer),sum(unique[good[j]][1] for j in answer)
    if reduce(or_, good, 0) != full:
        raise ValueError('some columns cannot be covered')
    choices = [[] for _ in range(count)]
    for j, mask in enumerate(good):
        for i in bits(mask):
            choices[i].append(j)
    order = sorted(range(count), key=lambda i: len(choices[i]))

    @lru_cache(None)
    def solve(left):
        if not left:
            return ()
        i = next(i for i in order if left & (1 << i))
        branches = sorted(choices[i], key=lambda j: (good[j] & left).bit_count(), reverse=True)
        best = None
        seen = []
        for j in branches:
            rest = left & ~good[j]
            if not rest and not priced:
                return (j,)
            if not priced and any(old & rest == old for old in seen):
                continue
            seen.append(rest)
            if best and rest:
                width = max((v & rest).bit_count() for v in good)
                if 1 + (rest.bit_count() + width - 1) // width >= len(best)+priced:
                    continue
            trial = (j,) + solve(rest)
            if best is None or cost(trial) < cost(best):
                best = trial
        return best
    answer = solve(full)
    assert reduce(or_, (good[j] for j in answer), 0) == full
    return sorted(unique[good[j]][0] for j in answer), solve.cache_info().currsize


def _key(x):
    return json.dumps(x, ensure_ascii=False, sort_keys=True, separators=(',', ':'), allow_nan=False)


def plan(doc):
    """Tests are [name, answer vector] or [name, answer vector, peak load].

    Minimize query count subject to an optional per-query cap. A proposed
    plan doesn't see labels. Query answers can be any exact JSON values.
    With minimize_load=true, break ties by total load.
    """
    worlds = doc['worlds']
    if (not isinstance(worlds, list) or not worlds or
            any(not isinstance(w,str) or not w for w in worlds) or
            len(set(worlds)) != len(worlds)):
        raise ValueError('worlds must be distinct nonempty names')
    cap = doc.get('peak')
    if cap is not None and (type(cap) is not int or cap < 0):
        raise ValueError('invalid peak')
    if 'against' in doc and doc['against'] not in worlds:
        raise ValueError('unknown reference')
    if not isinstance(doc['tests'], list):
        raise ValueError('expected list of tests')
    tests, seen, rejected = [], set(), []
    for row in doc['tests']:
        if not isinstance(row, list) or len(row) not in (2,3):
            raise ValueError('expected [name, answers, optional peak load]')
        name, vals = row[:2]
        load = row[2] if len(row) == 3 else 1
        if (not isinstance(name,str) or not name or name in seen or
                type(load) is not int or load < 0 or not isinstance(vals,list) or
                len(vals) != len(worlds)):
            raise ValueError('invalid name, load or prediction vector')
        seen.add(name)
        if cap is not None and load > cap:
            rejected.append(name)
        else:
            tests.append((name, [_key(v) for v in vals], load))
    same = {}
    for i in range(len(worlds)):
        same.setdefault(tuple(v[i] for _,v,_ in tests), []).append(i)
    reps = [v[0] for v in same.values()]
    if 'against' in doc:
        j = worlds.index(doc['against'])
        pairs = [(j,g[0]) for g in same.values() if j not in g]
    else:
        pairs = list(combinations(reps,2))
    rows = [sum(1<<k for k,(i,j) in enumerate(pairs) if v[i] != v[j]) for _,v,_ in tests]
    pay = doc.get('minimize_load',False)
    if not isinstance(pay,bool):
        raise ValueError('minimize_load must be boolean')
    ids, states = cover(rows, list(range(len(rows))), len(pairs),
                        [t[2] for t in tests] if pay else None)
    # Private pairs make every selected question necessary within this cover.
    selected = []
    for a in ids:
        alone = rows[a] & ~reduce(or_,(rows[b] for b in ids if b != a),0)
        i,j = pairs[next(bits(alone))]
        name, _, load = tests[a]
        selected.append(dict(name=name,load=load,private=[worlds[i],worlds[j]]))
    return dict(mode='against' if 'against' in doc else 'all', reference=doc.get('against'),
                worlds=len(worlds),classes=len(reps),pairs=len(pairs),
                complete=all(len(g)==1 or ('against' in doc and worlds.index(doc['against']) not in g)
                             for g in same.values()),
                tied=[[worlds[j] for j in g] for g in same.values() if len(g)>1],
                skipped=rejected,selected=selected,calls=len(ids),states=states,
                load=sum(tests[a][2] for a in ids),peak=max((tests[a][2] for a in ids),default=0))


def main(path):
    import sys
    if path == '-':
        return plan(json.load(sys.stdin))
    with open(path,encoding='utf8') as src:
        return plan(json.load(src))
