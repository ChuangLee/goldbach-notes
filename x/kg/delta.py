"""Finite differences of upward predicates.

A family is a disjunction of conjunctions of atoms. A signed term (p,n)
accepts S iff p <= S and n is disjoint from S. E.g. sites that must exist
and sites that must be absent, or premises to establish and rivals to test.
No implication is obtained from a citation or from textual similarity.
"""
from logic import minimal


def blocker(family, *, limit=None):
    """All minimal sets meeting every member. [] and [[]] are dual."""
    choices = [frozenset()]
    for edge in minimal(family):
        keep, expand = [], []
        for c in choices:
            (keep if c & edge else expand).append(c)
        if limit is not None and len(keep) + len(expand)*len(edge) > limit:
            raise ValueError('blocker expansion exceeds limit')
        choices = minimal(keep + [s | {a} for s in expand for a in sorted(edge)])
    return choices


def difference(positive, negative, *, limit=None):
    """Prime intervals for up(positive) minus up(negative), with deletion tests."""
    plus, minus = minimal(positive), minimal(negative)
    result = []
    for p in plus:
        if any(m <= p for m in minus):
            continue
        for n in blocker((m-p for m in minus), limit=limit):
            # p is the witness at each positive deletion. For a removed negative
            # restriction x, p union m newly satisfies the competing predicate.
            release = [[x, sorted(next(m for m in minus if (m & n) == {x}))]
                       for x in sorted(n)]
            result.append(dict(on=sorted(p), off=sorted(n), release=release))
            if limit is not None and len(result)>limit:
                raise ValueError('difference exceeds limit')
    return result


def accepts(term, active):
    active = frozenset(active)
    return active.issuperset(term['on']) and active.isdisjoint(term['off'])


def missing(term, active):
    """Least edit coerces a given set into one specified interval."""
    active = frozenset(active)
    return [sorted(set(term['on'])-active), sorted(active.intersection(term['off']))]


def separate(target, rivals):
    """All inclusion-minimal projections on which no rival imitates target."""
    need = {}
    for name, word in rivals:
        if len(word) != len(target):
            raise ValueError('unequal reading widths')
        diff = frozenset(j for j,(x,y) in enumerate(zip(target,word)) if x!=y)
        need.setdefault(diff, name)
    if frozenset() in need:
        return dict(collision=need[frozenset()], choices=[])
    choices = []
    for s in blocker(need,limit=20000):
        # Every purchased reading comes with a rival if that reading is erased.
        choices.append([[j, next(need[e] for e in need if e & s == {j})] for j in sorted(s)])
    return dict(collision=None, choices=choices)


def effects(boxes, probes, *, limit=4096):
    """Lift a family of signed terms. Produce bit columns indexed by probes.
    Equal columns at this stage mean the probes have not separated two terms.
    """
    if len(boxes)*len(probes)>limit:
        raise ValueError('effect matrix exceeds limit')
    return [[int(accepts(box,p)) for p in probes] for box in boxes]


def distinguish(rows):
    """In either orientation, return the least experiments distinguishing the rows."""
    if not rows:
        return dict(same=[], tests=[[]])
    if len(rows)>1024:
        raise ValueError('too many rows')
    if any(len(r)!=len(rows[0]) for r in rows):
        raise ValueError('unequal reading widths')
    same, edges = [], set()
    for i,a in enumerate(rows):
        for j in range(i):
            e = frozenset(k for k,(x,y) in enumerate(zip(a,rows[j])) if x!=y)
            if e:
                edges.add(e)
            else:
                same.append([j,i])
    return dict(same=same,tests=[sorted(s) for s in blocker(edges,limit=20000)])


def learn(X,y):
    """Induce all minimal exact lookup programs. Always expose the first
    indistinguishable opposite pair when a proposed representation fails.
    """
    if (not X or not X[0] or len(X)!=len(y) or len(X)>1024 or
            any(len(r)!=len(X[0]) for r in X)):
        raise ValueError('expected rectangular observations with one label per row')
    from itertools import combinations
    need={}
    for i,j in combinations(range(len(X)),2):
        if y[i]!=y[j]:
            edge=frozenset(k for k,(a,b) in enumerate(zip(X[i],X[j])) if a!=b)
            if not edge:
                return dict(width=len(X[0]),collision=[i,j],rules=[])
            need.setdefault(edge,[i,j])
    result=[]
    for c in blocker(need,limit=20000):
        selected=sorted(c)
        deletes=[next(need[e] for e in need if e & c=={k}) for k in selected]
        table=[]
        for row,label in zip(X,y):
            v=[[row[j] for j in selected],label]
            if v not in table:
                table.append(v)
        result.append(dict(read=selected,delete=deletes,table=table))
    return dict(width=len(X[0]),collision=None,rules=result)


def predict(model,X):
    """Keep disagreements and unknown projections visible."""
    if any(len(r)!=model['width'] for r in X):
        raise ValueError('domain changed')
    out=[]
    for row in X:
        guesses=[]
        for rule in model['rules']:
            w=[row[j] for j in rule['read']]
            guesses.append([y for v,y in rule['table'] if v==w])
        out.append(guesses)
    return out
