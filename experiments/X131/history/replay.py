"""Finite exact checks for X131/history. All clocks in the games are fixed data."""
import json
from collections import Counter
from fractions import Fraction
from itertools import combinations, product
from math import exp, fsum, log, log1p, log2


def powerset(n):
    for k in range(n + 1):
        yield from combinations(range(n), k)


def projected_counts(words, which):
    return Counter(tuple(w[i] for i in which) for w in words)


def nested_capacity(words, scales):
    """F in bits times the clock scale. The terminal payoff is zero."""
    order = sorted(range(len(scales)), key=lambda i: -scales[i])
    children = {}
    for w in words:
        row = tuple(w[i] for i in order)
        for k, symbol in enumerate(row):
            children.setdefault(row[:k], set()).add(symbol)

    def visit(prefix):
        k = len(prefix)
        if k == len(order):
            return 0.0
        b = scales[order[k]]
        values = [visit(prefix + (s,)) for s in sorted(children[prefix])]
        high = max(values)
        return high + b * log2(fsum(2 ** ((x - high) / b) for x in values))

    return visit(())


def partial_merger():
    # 8 incoming choices merge into 2 groups, followed by one edge per group.
    result = []
    for split in (1, 3, 4):
        words = [(j, j, int(j >= split)) for j in range(8)]
        full = [[row[:i + 1] for i in range(3)] for row in words]
        for scales in [(1, 1, 4), (4, 1, 1)]:
            true = nested_capacity(words, scales)
            redrawn = nested_capacity(full, scales)
            expected = (4 * log2(split ** 0.25 + (8 - split) ** 0.25)
                        if scales[-1] == 4 else 12.0)
            assert abs(true - expected) < 1e-10
            assert abs(redrawn - 12) < 1e-10
            result.append(dict(group_sizes=[split, 8 - split], scales=scales,
                               true=round(true, 8), redraw=round(redrawn, 8)))
    return result


def robust_game(words, shifts, clocks):
    """Direct max over histories, min over observers, all read the same table."""
    best = None
    for w in words:
        outcomes = [sum(table[(x + g) % len(table)]
                        for table, x, g in zip(clocks, w, y)) for y in shifts]
        value = min(outcomes)
        if best is None or value > best["value"]:
            best = dict(value=value, history=w, worst=shifts[outcomes.index(value)])
    return best


def paired_shapes():
    L = 8
    cross = sorted({(x, 0) for x in range(L)} | {(0, y) for y in range(L)} | {(1, 1)})
    stripes = [(x, (x + b) % L) for x in range(L) for b in (0, 1)]
    card = [len(projected_counts(cross, j)) for j in powerset(2)]
    assert card == [len(projected_counts(stripes, j)) for j in powerset(2)]
    assert all(len(set(projected_counts(stripes, j).values())) == 1 for j in powerset(2))
    observers = sorted({(x, 0) for x in range(L)} | {(0, y) for y in range(L)})
    clocks = [[1, 2, 4, 5, 6, 8, 11, 12], [1, 2, 3, 5, 7, 9, 10, 13]]
    bad = robust_game(cross, observers, clocks)
    good = robust_game(stripes, observers, clocks)
    assert (bad["value"], good["value"]) == (3, 13)
    return dict(projections_in_order=["empty", "first", "second", "both"],
                sizes=card, raw=clocks, cross=bad, stripes=good)


def diagonal_budget():
    # X={(u,u)}, L=256, a=(1,1). w_i,0=4 bits and all others zero.
    L = 256
    rank = int(log2(L))
    w = rank // 2
    shifts = [(i, 0) for i in range(1, L)] + [(0, i) for i in range(1, L)]
    primal = min(w * ((s == 0) + (t == 0)) for s, t in shifts)
    peaks = [Fraction(max(Counter(y[j] for y in shifts).values()), len(shifts))
             for j in range(2)]
    dual = max(peaks) * rank
    assert 2 * w == rank and primal == dual == 4
    # Thresholds in nats are w*log(2)/2 here. Compare the exact second moment
    # by summing ALL ordered pairs of planted histories, including collisions.
    assert w * log(2) >= 1
    ratios = {}
    for k in [1, 2]:
        hit = 2 ** (k * w // 2)
        moment = Fraction(sum(hit if u == v else 1 for u in range(L)
                              for v in range(L)), L * L)
        assert moment == 1 + Fraction(hit - 1, L)
        assert moment <= 4 ** k
        ratios[k] = str(moment)
    return dict(alphabet=L, ranks_bits=[0, rank, rank, rank], peaks=list(map(str, peaks)),
                lower_allocation_bits=primal, upper_distribution_bits=str(dual),
                density_second_moment=ratios)


def xor_word(mask, shares):
    out = 0
    for start in range(0, len(mask), shares):
        out = 2 * out + sum(mask[start:start + shares]) % 2
    return out


def observer_gate(bits=2, shares=2):
    # Finite analogue. All ordinary cells have two addresses, the final has 2^bits.
    # Preserve multiplicities of observer actions for the joint-law test.
    pairs = bits * shares
    L = 2 ** bits
    tied, free = [], []
    for mask in product((0, 1), repeat=pairs):
        target = xor_word(mask, shares)
        for moves in product((0, 1), repeat=pairs):
            shifts = tuple(moves[j] if b == mask[j] else 0
                           for j in range(pairs) for b in (0, 1))
            tied.append(shifts + (target,))
            free.extend(shifts + (t,) for t in range(L))
    # For any queried set, compare the two exact pushforwards, multiplicity included.
    matched = Counter()
    mismatches = []
    for dim in range(1, shares + 2):
        for J in combinations(range(2 * pairs + 1), dim):
            left = projected_counts(tied, J)
            right = projected_counts(free, J)
            if Counter({v: n * L for v, n in left.items()}) == right:
                matched[dim] += 1
            else:
                mismatches.append(J)
    assert mismatches and min(map(len, mismatches)) == shares + 1
    # Synthetic positive array chosen to make the lower and upper witnesses visible.
    clocks = [[1, 2 * L + i] for i in range(2 * pairs)] + [list(range(1, L + 1))]
    paths = [tuple(b for pair in word for b in pair) + (0,)
             for word in product(((0, 0), (1, 0), (0, 1)), repeat=pairs)]
    tied = sorted(set(tied))
    free = sorted(set(free))
    no_gate = sorted({y[:-1] for y in tied})
    assert no_gate == sorted({y[:-1] for y in free})
    joint = robust_game(paths, tied, clocks)
    apart = robust_game(paths, free, clocks)
    erased = robust_game([w[:-1] for w in paths], no_gate, clocks[:-1])
    assert joint["value"] == 2 * pairs + L
    assert apart["value"] == 2 * pairs + 1
    assert erased["value"] == 2 * pairs
    return dict(bits=bits, shares=shares, paths=len(paths), raw=clocks,
                support_counts=[len(tied), len(free)], joint_agreement_by_order=matched,
                first_difference=mismatches[0], indices_start_at=0,
                coupled=joint, independent=apart, last_cell_removed=erased)


def growth():
    result = []
    for k in (1, 2, 3, 4, 5):
        d, m = 2, 2 ** k
        N = m * d
        # The bound on a block failing to have a slow clock at every cell.
        first = 2 ** (m // 2)
        gap = 2 ** (m * N // 2) - first
        # Keep the logarithm when the probability itself underflows.
        log_bound = -first + log1p(2 * N * exp(-min(gap, 740)))
        result.append(dict(k=k, pairs=N, terminal_bits=m, ordinary_bits=m * N,
                           failure_log_bound_approx=round(log_bound, 12)))
    return result


def horizon_ratios():
    """All four-slot observations of two uniform bits by binary linear maps."""
    n = 4
    subsets = list(powerset(n))
    # Columns 0,1,2,3 read respectively zero, first bit, second bit, xor.
    ranks = set()
    for columns in product(range(4), repeat=n):
        rank = tuple(min(2, len({columns[i] for i in J} - {0})) for J in subsets)
        ranks.add(rank)

    def chain(a, J):
        return 1 + sum(1 - Fraction(a[i], a[j]) for i, j in zip(J, J[1:]))

    checked = 0
    examples = []
    for a in product((1, 2, 4), repeat=n):
        rising = [J for J in subsets if J and all(a[i] < a[j]
                                                  for i, j in zip(J, J[1:]))]
        L = [max(chain(a, J) for J in rising if J[0] >= m) for m in range(n)]
        D = [max(L[j] for j in range(i + 1) if a[j] <= a[i]) for i in range(n)]
        for rank in ranks:
            h = dict(zip(subsets, rank))
            v = [sum(h[tuple(i for i in range(t) if a[i] >= threshold)]
                     for threshold in range(1, max(a) + 1)) for t in range(n + 1)]
            w = [Fraction(v[i + 1] - v[i], a[i]) / D[i] for i in range(n)]
            assert all(sum(w[i] for i in J) <= h[J] for J in subsets)
            assert all(sum(w[i] * a[i] for i in range(t)) * L[0] >= v[t]
                       for t in range(1, n + 1))
            checked += 1
        # A single repeated bit along a maximizing chain meets all prefix targets.
        J = max(rising, key=lambda K: chain(a, K))
        old = 0
        used = Fraction(0)
        income = Fraction(0)
        for i in J:
            new = Fraction(a[i] - old, a[i]) / L[0]
            used += new
            income += new * a[i]
            assert income * L[0] == a[i]
            old = a[i]
        assert used == 1
        if a in ((1, 2, 4, 1), (4, 4, 2, 1), (1, 4, 1, 4)):
            examples.append(dict(scales=a, maximizing_chain=J,
                                 best_universal_fraction=str(Fraction(1) / L[0])))
    return dict(rank_functions=len(ranks), scale_vectors=3**n, combinations=checked,
                exact_checks_per_combination=len(subsets) + n, examples=examples)


if __name__ == "__main__":
    print(json.dumps(dict(merger_bits=partial_merger(), paired=paired_shapes(),
                          diagonal=diagonal_budget(), gates=[observer_gate(), observer_gate(1, 3)],
                          growth=growth(), horizons=horizon_ratios()),
                     ensure_ascii=False, indent=2, sort_keys=True))
