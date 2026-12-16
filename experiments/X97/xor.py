"""Regenerate with python3.11 -B xor.py > xor.json. Integer bit i is coordinate i."""
from collections import Counter
from itertools import combinations, combinations_with_replacement, product
from functools import reduce
from operator import xor
from random import Random
import json


def bits(x):
    while x:
        low = x & -x
        yield low.bit_length() - 1
        x ^= low


def apply(h, x):
    return reduce(xor, (h[i] for i in bits(x)), 0)


def kernel(h):
    piv, null = {}, []
    for i, col in enumerate(h):
        x = 1 << i
        while col:
            p = col.bit_length()
            if p not in piv:
                piv[p] = col, x
                break
            v, w = piv[p]
            col, x = col ^ v, x ^ w
        if not col:
            null.append(x)
    return null


def outer(x, y, width):
    return sum(y << (width * i) for i in bits(x))


def tensor(vectors, width):
    out = 1
    for x in vectors:
        out = outer(out, x, width)
    return out


def syndrome_bfs(h, s):
    previous = {0: ()}
    layer = [0]
    sizes = [1]
    while s not in previous:
        nxt = []
        for old in layer:
            for j, col in enumerate(h):
                z = old ^ col
                if z not in previous:
                    previous[z] = previous[old] + (j,)
                    nxt.append(z)
        assert nxt
        sizes.append(len(nxt))
        layer = nxt
    return previous[s], sizes


def tests(h, s, width):
    for a in range(1 << width):
        if (a & s).bit_count() % 2:
            yield sum((1 << i) for i, col in enumerate(h)
                      if (col & a).bit_count() % 2)


def profile(h, s, width):
    # The columns of A given below span ker H. Each element of the returned
    # spectra is an actual count of binary vectors, with no row permutation quotient.
    a = kernel(h)
    assert len(h) - len(a) == width
    idx, _ = syndrome_bfs(h, s)
    b = sum(1 << i for i in idx)
    assert apply(h, b) == s and all(apply(h, z) == 0 for z in a)
    cosets = [Counter(), Counter()]
    checks = [Counter(), Counter()]
    for v in range(1 << len(h)):
        z = apply(h, v)
        if z == 0 or z == s:
            cosets[z == s][v.bit_count()] += 1
        if all(not (v & c).bit_count() % 2 for c in a):
            checks[(v & b).bit_count() % 2][v.bit_count()] += 1
    assert min(cosets[1]) == len(idx)
    assert sum(checks[1].values()) == (1 << (width - 1))
    assert checks[1] == Counter(v.bit_count() for v in tests(h, s, width))
    return dict(n=len(h), rank_A=len(a), w=min(checks[1]), r=min(cosets[1]),
                homogeneous_edits=cosets[0], edits=cosets[1],
                vanishing_checks=checks[0], conflicts=checks[1]), dict(
                    H_columns=h, s=s, A_columns=a, b=b)


def padded(m, which):
    W = (1 << (m - 1)) - 1
    if which == 'F':
        u = list(range(1, 1 << m)) + list(range(1, 2 * (W - 1), 2))
        return [1 + 2*x for x in u], 1
    vs = (list(range(1 << (m - 2))) * 2)[1:]
    return [(1 << i) | (v << 3) for i in range(3) for v in vs], 7


def small_squares():
    reports = {}
    for name in ('F', 'D'):
        h, s = padded(3, name)
        prof, instance = profile(h, s, 4)
        columns = [outer(x, y, 4) for x in h for y in h]
        target = outer(s, s, 4)
        support, sizes = syndrome_bfs(columns, target)
        assert len(support) == dict(F=7, D=9)[name]
        assert reduce(xor, (columns[i] for i in support)) == target
        w2 = min(x.bit_count() for x in tests(columns, target, 16))
        assert w2 == 9
        a = instance['A_columns']
        # Also check the row/column model on the original 9 by 9 grid.
        legal = [outer(x, 1 << i, 9) for x in a for i in range(9)]
        legal += [outer(1 << i, x, 9) for x in a for i in range(9)]
        assert all(not apply(columns, x) for x in legal)
        assert len(legal) - len(kernel(legal)) == 81 - 16
        reports[name] = dict(instance=instance, profile=prof, w2=w2,
                             rank_grid=65, r2=len(support),
                             one_repair=[divmod(i, 9) for i in support],
                             shortest_distance_layer_sizes=sizes)
    return reports


def geometric_search():
    """Fixed random stream. Sift by checks, without looking up any grid distance."""
    rng = Random(20261216)
    u = list(range(1, 32))
    masks = [sum(1 << x for x in u if not (x & a).bit_count() % 2)
             for a in range(32)]
    planes = sorted({v & w for v, w in combinations(masks[1:], 2)})
    assert len(planes) == 155
    for n in (10, 11):
        seen = {}
        for i in range(5000):
            group = sorted(list(range(1, 8)) + rng.sample(u[7:], n-7)
                           if i % 2 else rng.sample(u, n))
            sample = sum(1 << x for x in group)
            signature = tuple(sorted((sample & v).bit_count() for v in masks))
            if signature[-2] == n or signature[0] < 3:
                continue
            good = any(sample & p == p for p in planes)
            if not any(x ^ y in group for x, y in combinations(group, 2)):
                continue
            if (not good, signature) in seen:
                seen[good, signature] = group
                return [seen[b, signature] for b in (True, False)], n, i + 1
            seen[good, signature] = group
    raise AssertionError("no match")


def first_axis_multisets(h, s, k_max):
    # An independent obstruction for a pair. Every contraction of the first
    # axis fixing s gives a repair on the second axis of size at least three.
    # The first coordinate requires an odd total number of retained cells.
    masks = sorted(tests(h, s, 6), key=int.bit_count)
    result = {}
    for k in range(1, k_max + 1, 2):
        survivors, count = [], 0
        for row in combinations_with_replacement(range(len(h)), k):
            count += 1
            if all(sum(1 for j in row if m & (1 << j)) >= 3 for m in masks):
                survivors.append(row)
        result[k] = dict(tried=count, possible=survivors)
    return result


def equal_spectra():
    pair, n, steps = geometric_search()
    profiles, examples = [], []
    for i, group in enumerate(pair):
        h, s = [1 + 2*x for x in group], 1
        prof, example = profile(h, s, 6)
        profiles.append(prof)
        trials = first_axis_multisets(h, s, 7)
        assert not any(trials[k]['possible'] for k in (1, 3, 5))
        if not i:
            d = trials[7]['possible'][0]
            support = list(zip(d, d))
        else:
            assert not trials[7]['possible']
            idx, _ = syndrome_bfs(h, s)
            support = list(product(idx, repeat=2))
        assert reduce(xor, (outer(h[j], h[k], 6) for j, k in support)) == 1
        examples.append(dict(u=group, instance=example, square_r=len(support),
                             square_w=prof['w']**2, repair=support,
                             first_axis=trials))
    assert profiles[0] == profiles[1]
    assert [p['square_r'] for p in examples] == [7, 9]
    return dict(seed=20261216, n=n, samples_this_length=steps,
                shared=profiles[0], examples=examples)


def powers():
    results = []
    for m in range(3, 7):
        width, W = m + 1, (1 << (m - 1)) - 1
        f, s = padded(m, 'F')
        d, t = padded(m, 'D')
        assert len(f) == len(d) == 3*W
        for h, y in ((f, s), (d, t)):
            assert len(h) - len(kernel(h)) == width
            assert min(v.bit_count() for v in tests(h, y, width)) == W
            assert len(syndrome_bfs(h, y)[0]) == 3
        for k in range(1, m):
            # Check only the claimed upper certificates, avoiding a (3W)^k array.
            diag = [(1+2*x,) * k for x in range(1, 1 << (k+1))]
            blocks = list(product((1, 2, 4), repeat=k))
            for h, y, cells in ((f, s, diag), (d, t, blocks)):
                assert all(x in h for cell in cells for x in cell)
                assert reduce(xor, (tensor(c, width) for c in cells)) == tensor((y,)*k, width)
            results.append(dict(m=m, k=k, rows=3*W, rank_A=3*W-width, w_k=W**k,
                                F_upper_verified=len(diag), D_upper_verified=len(blocks)))
    return results


def fano_cube():
    """Third power after the equality criterion has stopped applying."""
    h = {u: 1 + 2*u for u in range(1, 8)}
    lines = [set(x for x in h if not (x & a).bit_count() % 2) for a in h]
    cells = [(1, 1, 1)]
    cells.extend((2*(1+i)+e, 2*(1+j)+e, 2*(1+(i+j)%3)+e)
                 for i, j, e in product(range(3), range(3), range(2)))
    assert len(cells) == len(set(cells)) == 19
    assert reduce(xor, (tensor((h[u] for u in c), 4) for c in cells)) == 1
    # Weight 17 forces one exceptional line on the first axis and all
    # regular lines induce permutations in the other two projections.
    for special in lines:
        freq = {x: 2 + (x in special) for x in h}
        assert sum(freq.values()) == 17
        assert all(sum(freq[x] for x in line) == 7 + 2*(special == line)
                   for line in lines)
        for x in set(h) - special:
            assert all(any({x, x2} <= line and line != special
                           for line in lines) for x2 in h)
    return dict(m=3, k=3, w=27, r=19, lines=[sorted(v) for v in lines],
                upper_cells_u=cells, lower_exceptional_line_patterns=len(lines))


def contrasting_signs():
    # Without r>=3 opposite columns can cancel. Tensoring the two independent
    # basis columns gives a uniquely supported repair of size 2^k.
    h, s = [2, 3], 1
    cols = [outer(x, y, 2) for x in h for y in h]
    assert len(syndrome_bfs(cols, 1)[0]) == 4
    return dict(columns=h, s=s, r=2, r2=4)


if __name__ == '__main__':
    print(json.dumps(dict(encoding='little-endian integer bits, zero-based cell indices',
                          small_squares=small_squares(),
                          equal_spectra=equal_spectra(),
                          upper_witnesses=powers(),
                          after_threshold=fano_cube(),
                          dropped_condition=contrasting_signs()),
                     ensure_ascii=False, indent=2))
