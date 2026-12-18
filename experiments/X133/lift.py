"""Replay a finite section of LIFT. No third-party modules. stdout is JSON."""
from bisect import bisect_right
from fractions import Fraction as F
import hashlib
import json
from math import gcd, exp, isqrt
import random
from math import log


def conv(a, b):
    m = len(a)
    return [sum(a[i] * b[(n-i) % m] for i in range(m)) for n in range(m)]


def check_signs():
    out = {}
    for q in (3, 5, 7, 9, 15, 21, 45, 105):
        u = [F(int(gcd(i, q) == 1), sum(gcd(j, q) == 1 for j in range(q))) for i in range(q)]
        v = []
        for i in range(q):
            a = F(1)
            for p in (3, 5, 7):
                if q % p == 0:
                    a *= 2 - F(p * int(i % p != 0), p-1)
            v.append(a / q)
        assert all(x > 0 for x in v) and sum(v) == 1
        assert conv(u, u) == conv(v, v)
        out[q] = {"min_mass": str(min(v)), "triple_zero": [
            str(conv(conv(u, u), t)[0]) for t in (u, v)]}
    return out


def sieve(n):
    v = bytearray(b"\1")*(n+1)
    v[0:2] = b"\0\0"
    for p in range(2, isqrt(n)+1):
        if v[p]:
            v[p*p::p] = b"\0"*((n-p*p)//p+1)
    return v


def solve(a, b):
    k = len(b)
    rows = [list(r)+[s] for r, s in zip(a, b)]
    for i in range(k):
        x = rows[i][i]
        rows[i] = [v/x for v in rows[i]]
        for j in range(k):
            if j != i:
                y = rows[j][i]
                rows[j] = [v-y*w for v, w in zip(rows[j], rows[i])]
    return [row[-1] for row in rows]


def entropy(z, target):
    k = target[0]
    params = [log(k/(len(z)-k)), 0., 0.]
    for _ in range(50):
        a, b, c = params
        w = [1/(1+exp(-max(-50., min(50., a+b*v+c*v*v)))) for v in z]
        err = [s - sum(t*v**r for t, v in zip(w, z)) for r, s in enumerate(target)]
        if max(map(abs, err)) < 1e-8:
            return w
        mat = [sum(t*(1-t)*v**r for t, v in zip(w, z)) for r in range(5)]
        d = solve([mat[i:i+3] for i in range(3)], err)
        params = [s+h/max(1., max(map(abs, d))/8) for s, h in zip(params, d)]
    raise AssertionError('outside moment domain')


def choose(ws, target, L, audit):
    # ws is in integer coordinates measured from the left endpoint.
    k = round(target[0])
    assert abs(k-target[0]) < 1e-6 and 0 < k < len(ws)
    z = [v/L for v in ws]
    powers = [len(z), sum(z), sum(v*v for v in z),
              sum(v**3 for v in z), sum(v**4 for v in z)]
    a, b, c = solve([powers[i:i+3] for i in range(3)], target)
    weights = [(c*v+b)*v+a for v in z]
    # The analytical proof works for large blocks. Report any finite failures.
    if min(weights) <= 0 or max(weights) >= 1:
        audit.append([min(weights), max(weights)])
        weights = entropy(z, target)
    assert 0 < min(weights) <= max(weights) < 1, (min(weights), max(weights), k)
    lower, upper = [], []
    total = 0.
    for i, t in enumerate(weights):
        total += t
        if i+1 == len(z):
            total = k
        if int(total) > len(lower):
            lower.append(i)
        if total > len(upper):
            upper.append(i)
    assert len(lower) == len(upper) == k
    first = sum(z[i] for i in lower)
    assert first >= target[1]-1e-7
    for j in range(k):
        if first <= target[1]:
            break
        i = lower[j]
        while i > upper[j] and first > target[1]:
            first += z[i-1]-z[i]
            i -= 1
        lower[j] = i
    gap = max(y-x for x, y in zip([0.]+z, z+[1.]))
    assert abs(first-target[1]) <= gap+1e-7
    assert abs(sum(z[i]**2 for i in lower)-target[2]) < 1.00001
    return [ws[i] for i in lower], gap, abs(first-target[1])


def vec(m):
    return [0.] * m


def U(v):
    # m is three times a power of two.
    m = len(v)
    L = m//3
    return [2/3 * (v[i]+v[(i+L)%m]+v[(i+2*L)%m])-v[i] for i in range(m)]


def group(values, m, offset, L, r):
    c = vec(m)
    for n in values:
        c[n%m] += ((n-offset)/L)**r
    return c


def fold(e, d):
    return [sum(e[i::d]) for i in range(d)]


def spread(e, m):
    return [e[i%len(e)]*len(e)/m for i in range(m)]


def test(seed, nblocks, forbidden, epoch, calibrated=True):
    g = random.Random(seed)
    n = nblocks**3
    is_prime = sieve(n)
    P = [p for p in range(3, n+1, 2) if is_prime[p]]
    raw = {a for a in range(9, n+1, 2) if not is_prime[a] and g.random() < .25*a**(-.25)}
    B = {a for a in raw if not any(t == 2*a or (t < 2*a and t-a in raw) for t in forbidden)}
    frozen = sorted(B)
    A = set(B)
    J = 36
    start = J**3
    m = d = 6
    pre = [p for p in P if p <= start]
    assert 2*start < min(forbidden)
    goal = U(group(pre, m, 0, 1, 0))
    for i in range(1, m, 2):
        options = [v for v in range(i, start+1, m) if v > 1 and not is_prime[v]
                   and v not in B and all(t-v not in B for t in forbidden)]
        cnt = round(goal[i])-sum(a%m == i for a in B if a <= start)
        old_choice = g.sample(options, cnt)
        if calibrated:
            prefix = [a for a in B if a <= start and a%m == i]
            correction = round(goal[i])-goal[i]
            desired = [cnt]+[U(group(pre, m, 0, start, r))[i]+correction-
                             sum((a/start)**r for a in prefix) for r in (1, 2)]
            old_choice, _, _ = choose(options, desired, start, [])
        A.update(old_choice)
    def initial(mm, end):
        aa = group([v for v in A if v <= end], mm, 0, 1, 0)
        pa = U(group(P[:bisect_right(P, end)], mm, 0, 1, 0))
        return [v-w for v, w in zip(aa, pa)]
    e = initial(m, start)
    changes, gaps, one = [], [], []
    compressed = []
    audit = []
    repairs = []
    for j in range(J, nblocks):
        x, y = j**3, (j+1)**3
        L = y-x
        if j in epoch:
            assert d == m
            m *= 2
            e = initial(m, x)
            changes.append({"at": x, "m": m, "old_error": round(max(map(abs, e)), 5)})
        ps = P[bisect_right(P, x):bisect_right(P, y)]
        bs = frozen[bisect_right(frozen, x):bisect_right(frozen, y)]
        Y = [U(group(ps, m, x, L, r)) for r in range(3)]
        bb = [group(bs, m, x, L, r) for r in range(3)]
        old = spread(fold(e, d), m)
        v = [a-b for a, b in zip(e, old)]
        lam = min([1.] + [.08*Y[0][i]/abs(v[i]) for i in range(m) if abs(v[i]) > 1e-6])
        counts = [round(a-b-lam*c) for a, b, c in zip(Y[0], old, v)]
        e = [a+b-c for a, b, c in zip(e, counts, Y[0])]
        if d != m and lam == 1:
            d = m
            changes[-1].update(done=y, remaining=round(max(map(abs, e)), 5))
        top = spread(fold(e, d), m)
        gg, oo = [], []
        for i in range(1, m, 2):
            lo = x+1+(i-1-x)%m
            possible = [a for a in range(lo, y+1, m) if not is_prime[a] and
                        a not in B and all(2*a != t and t-a not in A for t in forbidden)]
            W = [a-x for a in possible if not any(x < t-a < a and (t-a)%m == i
                                                   and not is_prime[t-a] for t in forbidden)]
            ta = [counts[i]-bb[0][i]]+[Y[r][i]-bb[r][i]+top[i] for r in (1, 2)]
            try:
                chosen, gap, err = choose(W, ta, L, audit)
                if audit:
                    repairs.append([j, i, *(round(a, 6) for a in audit.pop())])
            except AssertionError as exc:
                raise RuntimeError((j, i, len(W), ta)) from exc
            A.update(x+a for a in chosen)
            gg.append(gap)
            oo.append(err)
        gaps.append(max(gg))
        one.append(max(oo))
        if j % 10 == 0 or j+1 == nblocks:
            assert max(abs(a-b) for a, b in zip(e, initial(m, y))) < 1e-6
            compressed.append([y, m, round(max(gg), 6), round(max(oo), 6)])
    assert d == m and all(a > 1 and a%2 and not is_prime[a] for a in A)
    assert all(t-a not in A for a in A for t in forbidden)
    return sorted(A), P, frozen, changes, compressed, repairs


def sums_to(A, n):
    # A shift of the bitset gives every sum using that left endpoint.
    stack = bytearray((n+8)//8)
    for a in A:
        stack[a//8] |= 1 << (a%8)
    values = int.from_bytes(stack, 'little')
    even = ((1 << (n - n%2 + 2))-1)//3
    holes = even
    hits = 0
    for a in A:
        holes &= ~(values << a)
        hits += 1
        if hits >= 512:
            break
    full = set(A)
    out = []
    while holes:
        v = (holes & -holes).bit_length()-1
        holes ^= 1 << v
        if not any(v-a in full for a in A[:bisect_right(A, v//2)]):
            out.append(v)
    return out


def pairs(A, m, X):
    # Exact numerator for w(u)=(1-u)_+^4, grouped by the residue of the sum.
    k = bisect_right(A, X)
    mm = [[0]*5 for _ in range(m)]
    def step(v, s):
        c = mm[v%m]
        c[0] += s
        c[1] += s*v
        c[2] += s*v*v
        c[3] += s*v**3
        c[4] += s*v**4
    for v in A[:k]:
        step(v, 1)
    out = [0]*m
    for v in A[:k]:
        y = X-v
        while k and A[k-1] > y:
            k -= 1
            step(A[k], -1)
        if not k:
            break
        for a in range(1, m, 2):
            c, s, t, u, f = mm[a]
            out[(v+a)%m] += (((c*y-4*s)*y+6*t)*y-4*u)*y+f
    return out


def count_at(A, check):
    S = set(A)
    return [sum(n-v in S for v in A[:bisect_right(A, n)]) for n in check]


def trial(seed, T, j, check, cache, calibrated):
    A, P, frozen, changes, compressed, repairs = test(seed, 128, T, [j], calibrated)
    n = 128**3
    holes = sums_to(A, n)
    assert [v for v in holes if v >= min(T)] == T
    for S in (A, P):
        exact = [0]*12
        for v in S[:bisect_right(S, 700)]:
            for w in S[:bisect_right(S, 700)]:
                exact[(v+w)%12] += max(0, 700-v-w)**4
        assert exact == pairs(S, 12, 700)
    scales = {}
    for X in (240000, 500000, 1048576, n):
        if X not in cache:
            cache[X] = pairs(P, 12, X)
        R = pairs(A, 12, X)
        vals = []
        for m in (6, 12):
            diffs = [abs(a-b) for a, b in zip(fold(R, m), fold(cache[X], m))]
            den = X**4 * bisect_right(P, X)
            vals.append(round(sum(diffs)/den, 9))
        scales[X] = vals
    u = [sum(a%3 == i for a in A)/len(A) for i in range(3)]
    return dict(seed=seed, calibrated=calibrated, forbidden=T, count=len(A), P_count=len(P),
                A_sha256=hashlib.sha256(','.join(map(str, A)).encode()).hexdigest(),
                m3=[round(s, 7) for s in u], m3_triple_zero=round(conv(conv(u, u), u)[0], 7),
                anchors=len(frozen), assigned=check, ordered=count_at(A, check),
                prime_ordered=count_at(P, check), last_unassigned_hole=max(set(holes)-set(T)),
                switches=changes, quadratic_repairs=repairs, samples=compressed,
                sum_abs_over_residues_div_pi=scales)


def main():
    assert sums_to([3,5], 11) == [0,2,4]
    first = [2*44**3, 2*63**3, 2*91**3]
    second = [2*45**3+314, 2*65**3+1470, 2*90**3-500]
    check = sorted(first+second)
    cache = {}
    row = dict(exact=check_signs(), upto=128**3, moduli=[6, 12],
               trials=[trial(seed, T, j, check, cache, flag) for seed, T, j, flag in
                       [(7, first, 66, False), (491, second, 67, False),
                        (7, first, 66, True), (491, second, 67, True)]])
    print(json.dumps(row, ensure_ascii=False, indent=2))


if __name__ == '__main__':
    main()
