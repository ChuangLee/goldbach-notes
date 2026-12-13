"""One common cover, many one-dimensional budgets. All counts are nonnegative integers."""
from collections import Counter


def margins(slots, marks, views):
    """Rows use sets: a mark appearing on both ends of a slot is charged once."""
    if slots.keys() != marks.keys():
        raise ValueError("slot mismatch")
    return {j: Counter((q, slots[r][j]) for r, labels in marks.items() for q in labels)
            for j in views}


def price(slots, caps, labels, region, views=None):
    """Lower bound on empty slots. Each label separately pays its cheapest projection.
    The caller supplies the complete label universe and certified projection upper bounds.
    A missing entry in a sparse table means a certified zero, never an unknown.
    """
    views = list(caps if views is None else views)
    region = set(region)
    labels = list(labels)
    if not views or not region or not region <= slots.keys() or len(set(labels)) != len(labels):
        raise ValueError("empty views, bad region or duplicate labels")
    projection = {j: {slots[r][j] for r in region} for j in views}
    for j in views:
        if any(q not in labels or type(x) is not int or x < 0 for (q, _), x in caps[j].items()):
            raise ValueError("invalid upper bound or unknown label")
    charge = {}
    for q in labels:
        cost, lens = min((sum(caps[j].get((q, t), 0) for t in projection[j]), j)
                         for j in views)
        charge[q] = [cost, lens]
    total = sum(x for x, _ in charge.values())
    return dict(demand=len(region), charge=charge, cost=total, gap=len(region)-total,
                empty_at_least=max(0, len(region)-total))


def covered(slots, caps, marks):
    """Positive witness for the relaxed common-cover problem, with every slot occupied."""
    if marks.keys() != slots.keys() or not all(marks.values()):
        return False
    used = margins(slots, marks, caps)
    return all(n <= caps[j].get(k, 0) for j in caps for k, n in used[j].items())


def flat_cover(slots, caps, labels):
    """Fractional obstruction: constant label proportions satisfy every upper budget."""
    from fractions import Fraction
    if not slots or not caps:
        raise ValueError("empty input")
    labels = list(labels)
    if len(set(labels)) != len(labels):
        raise ValueError("duplicate label")
    if any(q not in labels or type(n) is not int or n < 0
           for counts in caps.values() for (q, _), n in counts.items()):
        raise ValueError("invalid upper bound or unknown label")
    sizes = {(j, t): n for j in caps
             for t, n in Counter(x[j] for x in slots.values()).items()}
    shares = {q: min(Fraction(caps[j].get((q, t), 0), n)
                     for (j, t), n in sizes.items()) for q in labels}
    total = sum(shares.values(), Fraction(0))
    return dict(total=str(total), blocks=total >= 1,
                shares={q: str(x / total) for q, x in shares.items()} if total >= 1 else {})


def minimum_views(views, losses):
    """Minimal hitting sets of the views lost by each *actual* full-cover alternative.
    Hitting these losses only rules out the supplied alternatives. Check a separate price.
    """
    pool = set(views)
    options = {frozenset()}
    for lost in losses:
        lost = set(lost) & pool
        new = {s | {j} for s in options for j in lost}
        options = {s for s in new if not any(t < s for t in new)}
    return [sorted(s) for s in sorted(options, key=lambda s: (len(s), sorted(s)))]


def ring(k, floor=0):
    """k core bits, one scarce capacity v, one control u. No arithmetic in the seeds."""
    if type(k) is not int or k < 5:
        raise ValueError("need k >= 5 for distinct edges and chords")
    name = lambda i: "x" + str(i % k)
    bits = [name(i) for i in range(k)]
    views = bits + ["u", "v"]
    labels = bits + ["h", "g"]
    slots, marks = {}, {}

    def add(row, ones, tags, u=1, v=0):
        slots[row] = dict({j: int(j in ones) for j in bits}, u=u, v=v)
        marks[row] = set(tags)

    for i in range(k):
        pair = [name(i), name(i+1)]
        add("edge"+str(i), pair, pair)
        add("chord"+str(i), [name(i-1), name(i+1)], [name(i-1)])
    add("a", [], ["h"], 0, 0)
    add("b", [], [], 1, 0)
    add("c", [], ["h", "g"], 1, 1)
    add("d", [], ["g"], 0, 1)
    # For every label, add a covered row at both poles. Each new zero row
    # raises the demand and the corresponding best upper budget by exactly one.
    if type(floor) is not int or floor < 0:
        raise ValueError("nonnegative floor required")
    for q in labels:
        for i in range(floor):
            add(f"lo.{q}.{i}", [], [q], 0, 0)
            add(f"hi.{q}.{i}", bits, [q], 1, 1)
    alternatives = {}
    for i in range(k):
        alternatives[name(i)] = (name(i), ["edge"+str((i-1) % k), "edge"+str(i)],
                                 ["b", "chord"+str(i)])
    alternatives["v"] = ("g", ["c"], ["b"])
    return slots, marks, views, labels, alternatives


def move(marks, change):
    q, old, new = change
    out = {r: set(tags) for r, tags in marks.items()}
    for r in old:
        out[r].remove(q)
    for r in new:
        if q in out[r]:
            raise ValueError("duplicate incidence")
        out[r].add(q)
    return out


def replay(k=5, detail=False, floor=0):
    slots, marks, views, labels, alternatives = ring(k, floor)
    caps = margins(slots, marks, views)
    flip = ("h", ["a","c"], ["b","d"])
    swapped = move(marks, flip)
    if margins(slots, swapped, views) != caps or swapped["a"] or not swapped["b"]:
        raise ValueError("the hole must move without changing the readings")
    losses = {}
    for tag, change in alternatives.items():
        alt = move(marks, change)
        m = margins(slots, alt, views)
        lost = [j for j in views if caps[j] != m[j]]
        if lost != [tag] or max(map(len, alt.values())) > 2 or not covered(
                slots, {j:caps[j] for j in views if j not in lost}, alt):
            raise ValueError("invalid deletion witness")
        losses[tag] = lost
    cores = minimum_views(views, losses.values())
    region = [r for r, s in slots.items() if not any(s[j] for j in cores[0])]
    cut = price(slots, caps, labels, region, cores[0])
    cells = {}
    for r, s in slots.items():
        cells.setdefault(tuple(s[j] for j in views), []).append(r)
    singles = [price(slots, caps, labels, rows)["gap"] for rows in cells.values()]
    least = min(caps[j][q,t] for q in labels for j in views for t in (0,1))
    if max(singles) > 0 or cut["gap"] != 1 or least != floor:
        raise ValueError("need a collective obstruction")
    result = dict(k=k, floor=least, slots=len(slots), incidences=sum(map(len, marks.values())),
                  individually_possible=all(x <= 0 for x in singles),
                  holes=["b","a"], lost=losses, minimal=cores, control="u",
                  price=cut, flat=flat_cover(slots, caps, labels))
    if detail:
        result.update(slots_by_id=slots, labels=labels, seed={r: sorted(s) for r,s in marks.items()},
                      flip=flip, edits=alternatives)
    return result


def lift(k, floor=0, detail=False):
    """Realize the incidence language on selected reflected pairs, not all divisors of N."""
    from math import isqrt, prod
    slots, marks, views, labels, edits = ring(k, floor)
    primes = []
    p = 7
    while len(primes) < len(labels) + len(views):
        if all(p % d for d in range(2, isqrt(p)+1)):
            primes.append(p)
        p += 2
    moduli = dict(zip(views, primes))
    tags = dict(zip(labels, primes[len(views):]))
    period = 2 * prod(primes)
    center = 3 * len(slots) * period + 1
    basis = {p: (period//p) * pow(period//p, -1, p) for p in primes}
    # Since the center is 1 mod every chosen prime, offset +/-1 places the
    # corresponding label on one end. View residues 2,3 never hit an end.
    def encode(incidence):
        pairs = {}
        for index, (r, bits) in enumerate(slots.items()):
            mask = sum((2+bits[j])*basis[p] for j,p in moduli.items())
            tags_here = sum((-1)**i * basis[tags[q]] for i,q in enumerate(sorted(incidence[r])))
            offset = index * period + (mask + tags_here) % period
            a, b = center-offset, center+offset
            if not (0 < a < b and a % 2 and b % 2 and a+b == 2*center):
                raise ValueError("invalid pair")
            if {q for q,p in tags.items() if a*b % p == 0} != incidence[r]:
                raise ValueError("wrong divisibility pattern")
            if {j:offset % p - 2 for j,p in moduli.items()} != bits:
                raise ValueError("wrong view")
            pairs[r] = [a,b]
        if len({a for a,b in pairs.values()}) != len(slots):
            raise ValueError("duplicate pair")
        return pairs
    cases = {"seed":marks, "flip":move(marks, ("h",["a","c"],["b","d"]))}
    cases.update({j:move(marks, edit) for j,edit in edits.items()})
    tables = {name:encode(m) for name,m in cases.items()}
    out = dict(N=2*center, views=moduli, labels=tags, cases=len(cases),
               scope="selected pairs, designated divisors only",
               complete_to_sqrt=False, same_endpoints=False)
    if detail:
        out["pairs"] = tables
    return out


def grow(args):
    """grow ring K [--floor T] [--lift] [--detail]"""
    import argparse
    p = argparse.ArgumentParser(description=grow.__doc__)
    p.add_argument("pattern", choices=["ring"])
    p.add_argument("k", type=int)
    p.add_argument("--floor", type=int, default=0)
    p.add_argument("--lift", action="store_true")
    p.add_argument("--detail", action="store_true")
    a = p.parse_args(args)
    out = replay(a.k, a.detail, a.floor)
    if a.lift:
        out["lift"] = lift(a.k, a.floor, a.detail)
    return out
