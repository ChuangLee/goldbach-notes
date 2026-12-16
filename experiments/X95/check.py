"""Run at repository root. Standard library only. Replay finite rank certificates."""
import json
from bisect import bisect_right
from collections import defaultdict
from math import isqrt, prod
from pathlib import Path

HERE = Path(__file__).resolve().parent
WITNESS = Path("experiments/X54/parity-witness.json")


def sieve(n):
    P = bytearray(b"\1") * (n+1)
    P[:2] = b"\0\0"
    for p in range(2, isqrt(n)+1):
        if P[p]:
            P[p*p::p] = bytes((n-p*p)//p+1)
    return P


def short(X, primes):
    R = isqrt(X)
    free = bytearray(b"\1")*(R+1)
    for p in primes:
        free[p*p::p*p] = bytes(R//(p*p))
    B = bytearray(X+1)
    for d in range(1, R+1, 2):
        if free[d]:
            for x in range(((X//(2*d)+1)//2*2+1)*d, X+1, 2*d):
                B[x] ^= 1
    return B


def reduce_mod(v, basis):
    for j in sorted(basis, reverse=True):
        if (v >> j) & 1:
            v ^= basis[j]
    return v


def insert(v, basis):
    while v:
        j = v.bit_length()-1
        if j not in basis:
            basis[j] = v
            break
        v ^= basis[j]


def upper(X, P, primes, B, table):
    """Audit rows only. Any non-smooth composite left alive is an error."""
    basis = {}
    n = 0
    for x in table:
        if not B[x] or P[x]:
            continue
        n += 1
        v, y = 0, x
        for i, p in enumerate(primes):
            while y % p == 0:
                v ^= 1 << i
                y //= p
            if y == 1:
                break
        assert y == 1
        insert(v, basis)
    return {"composites_left": n, "mu_rank": len(basis)}


def divisors(x, R):
    return {d for d in range(1, R+1, 2) if x % d == 0}


def certify(X, P, primes, N):
    """Each group XORs to {1}. Every transversal has full square-class rank."""
    R, lo = isqrt(X), X//2
    cut = 2*isqrt(R)
    band = [p for p in primes if p > cut]
    small = [p for p in primes if p <= cut]
    def real(x):
        return lo < x <= X and (N is None or lo < N-x <= X and P[N-x])

    def partner(d, used):
        for u in range((max(R, lo//d)//2)*2+1, X//d+1, 2):
            if P[u] and u not in used and real(d*u):
                return u

    # t = a^2, or a^2 b. For the latter the proper divisor sets are
    # div(a^2) XOR div(ab) XOR div(a). Pair those sets with private rows.
    options = sorted((a*a*b, a, b) for a in small for b in [1]+small
                     if a != b and R < a*a*b <= X//(cut+1))
    ts = [row[0] for row in options]
    used, groups, squares, blocked = set(), [], [], []
    for p in reversed(band):
        q = partner(p, set())
        if q is None:
            continue
        first = bisect_right(ts, lo//p)
        last = bisect_right(ts, X//p)
        cand = [(t, a, b) for t, a, b in options[first:last]
                if p*a > R and (b == 1 or p*b > R) and real(p*t)]
        if N and N % 3 and p % 3 == N % 3:
            assert all(b != 1 for t, a, b in cand)
            blocked.append(p)
        for t, a, b in sorted(cand, key=lambda z: z[2] != 1):
            ds = [a] if b == 1 else [a, a*a, a*b]
            if max(ds) > R:
                continue
            assigned = set()
            private = []
            for d in ds:
                u = partner(d, used | assigned)
                if u is None:
                    break
                assigned.add(u)
                private.append([d, u])
            else:
                groups.append([p, q, a, b, private])
                used.update(assigned)
                if b == 1:
                    squares.append(p)
                break
    # Independent check from the raw integers, including short divisors.
    assert len({p for p, *_ in groups}) == len(groups)
    seen = set()
    for p, q, a, b, private in groups:
        assert cut < p <= R < q and P[p] and P[q]
        assert 1 < a <= cut and 1 <= b <= cut and P[a] and (b == 1 or P[b])
        rows = [p*q, p*a*a*b]
        for d, u in private:
            assert u > R and P[u] and u not in seen and d in (a, a*a, a*b)
            seen.add(u)
            rows.append(d*u)
        total = set()
        for x in rows:
            assert real(x) and x % 2 and not P[x]
            total ^= divisors(x, R)
        assert total == {1}
    return dict(band=len(band), cut=cut, square_only=len(squares),
                blocked3=len(blocked), recovered3=len(set(blocked) & {g[0] for g in groups}),
                lower=len(groups), private=len(seen)), groups


def counts(X, rows, U=1050):
    mask = bytearray(X+1)
    for x in rows:
        mask[x] = 1
    return [sum(mask[d::d]) for d in range(1, U+1)]


def balance(E, F, word, X, P, B, m):
    """Match *all* unweighted sign parities too, using rows invisible to B."""
    left, right = set(E), set(F)
    target = word(prod(sorted(left ^ right)))
    shared = sorted(x for x in left & right if x % 3 == 0 and x//3 > 1050 and P[x//3])
    pairs, piv = [], {}
    # Each of these rows has the very same two divisors 1 and 3 up to 1050.
    for x, y in zip(shared[::2], shared[1::2]):
        assert not (B[x] or B[y])
        v, coeff = word(x*y), 1 << len(pairs)
        pairs.append((x, y))
        while v and v.bit_length()-1 in piv:
            w, c = piv[v.bit_length()-1]
            v, coeff = v ^ w, coeff ^ c
        if v:
            piv[v.bit_length()-1] = v, coeff
        if len(piv) == m:
            break
    assert len(piv) == m
    selected = 0
    while target:
        v, coeff = piv[target.bit_length()-1]
        target ^= v
        selected ^= coeff
    swaps = [(x, y) for j, (x, y) in enumerate(pairs) if selected >> j & 1]
    for x, y in swaps:
        left.remove(x)
        right.remove(y)
    assert word(prod(sorted(left ^ right))) == 0
    assert counts(X, left) == counts(X, right)
    return sorted(left), sorted(right), dict(pairs_tried=len(pairs), rank=len(piv),
        deletions=len(swaps), remove_E_F=swaps)


def old_rough(X, P, rows):
    """X41 scheme on this very window. Incidence rank of surviving composite edges."""
    z = int(X**(1/3))
    while (z+1)**3 <= X:
        z += 1
    while z**3 > X:
        z -= 1
    bound = X//(z+1)
    small = [p for p in range(3, isqrt(X)+1, 2) if P[p]]
    rough = bytearray(b"\x01")*(X+1)
    for p in small:
        if p > z:
            break
        rough[p::p] = bytes(X//p)
    space = {p:i for i,p in enumerate(p for p in range(z+1,bound+1) if P[p])}
    rank = {}
    alive, exact = 0, 0
    for x in rows:
        if not rough[x]:
            continue
        a = next((p for p in small if p > z and x % p == 0), None)
        if a is None:
            exact += 1
        else:
            b = x//a
            assert P[b]
            alive += 1
            insert((1 << space[a]) ^ (1 << space[b]), rank)
    assert exact == sum(P[x] for x in rows)
    return dict(z=z, ceiling=bound, full_diff_dim=len(space)-1,
                actual_rank=len(rank), composite_rows=alive, per_row_sieve_G=exact)


def twist(X, P, primes, B, tables):
    """Columns fixed by X alone. Test each product, without factoring its rows."""
    K = len(primes)
    mods = [p for p in range(X+1, len(P)) if P[p]][:K+16]
    assert len(mods) == K+16

    def word(n):
        return sum((pow(n % l, (l-1)//2, l) == l-1) << i for i, l in enumerate(mods))

    masks = [word(p) for p in primes]
    basis = {}
    for v in masks:
        insert(v, basis)
    assert len(basis) == K

    free = [i for i in range(len(mods)) if i not in basis]

    def pack(v):
        return hex(sum(((v >> j) & 1) << i for i, j in enumerate(free)))

    def first(v):
        for m in range(1, len(mods)+1):
            b, mask = {}, (1 << m)-1
            for w in masks:
                insert(w & mask, b)
            if reduce_mod(v & mask, b):
                return m

    result = dict(first_mod=mods[0], last_mod=mods[-1], columns=len(mods),
                  small_rank=len(basis), retained=len(mods)-len(basis))
    if "E" in tables:
        tables["E2"], tables["F2"], result["balance"] = balance(
            tables["E"], tables["F"], word, X, P, B, len(mods))
    for name, rows in tables.items():
        # Right rotation of labels by one within each residue. No position enters or leaves.
        buckets = defaultdict(list)
        for x in rows:
            buckets[x % 210].append(x)
        live = [x for x in rows if B[x]]
        rotated = [bucket[i-1] for bucket in buckets.values()
                   for i, x in enumerate(bucket) if B[x]]
        assert len(live) == len(rotated)
        raw = word(prod(live))
        out = reduce_mod(raw, basis)
        truth = [x for x in rows if P[x]]
        assert out == reduce_mod(word(prod(truth)), basis)
        result[name] = dict(rows=len(rows), G=len(truth), B1=len(live),
                            unweighted=hex(word(prod(rows))), mixed=hex(raw), quotient=pack(out), first=first(raw),
                            rotated=pack(reduce_mod(word(prod(rotated)), basis)),
                            copied_bit=first_copy(raw, masks))
        if len(truth) > 16:
            # An adversary chooses a nonempty all-prime subtable AFTER reading the columns.
            pivot = {}
            for i, p in enumerate(truth[:17]):
                v, coeff = reduce_mod(word(p), basis), 1 << i
                while v and v.bit_length()-1 in pivot:
                    w, c = pivot[v.bit_length()-1]
                    v, coeff = v ^ w, coeff ^ c
                if not v:
                    break
                pivot[v.bit_length()-1] = v, coeff
            losing = [p for j, p in enumerate(truth[:17]) if coeff >> j & 1]
            assert losing and not reduce_mod(word(prod(losing)), basis)
            result[name]["adaptive_zero"] = losing
    if "E" in tables:
        e, f = result["E2"], result["F2"]
        assert e["unweighted"] == f["unweighted"]
        assert e["quotient"] != f["quotient"] == "0x0"
        assert e["G"] == result["E"]["G"] and not f["G"]
        assert f["rotated"] != "0x0"
        # Re-encode the same mixed information by an older one-bit probe.
        # Ex post separation only, not a one-sided certificate of primality.
        a, b = tables["E2"], tables["F2"]
        l = mods[0]
        def odd(rows, d):
            return int(pow(prod(x for x in rows if x % d == 0) % l, (l-1)//2, l) == l-1)
        for d in range(1, 1051):
            left, right = odd(a, d), odd(b, d)
            if left != right:
                result["simple_split"] = dict(d=d, l=l, E2=left, F2=right)
                break
        assert "simple_split" in result
        # Fold all d after the join, independent of the row-first B implementation.
        for name in ("E2", "F2"):
            rows = tables[name]
            merged = 1
            for d in range(1, isqrt(X)+1, 2):
                if all(d % (p*p) for p in primes if p*p <= d):
                    merged *= prod(x for x in rows if x % d == 0)
            assert hex(word(merged)) == result[name]["mixed"]
    return result


def first_copy(raw, masks):
    bit = (raw & 1)
    return bit if not any(w & 1 for w in masks) else 0


def witness(A, P):
    w = json.loads(WITNESS.read_text())
    e, f = (set(w["exclusive_"+side+"_x"]) for side in "EF")
    assert not e & f and (e | f) <= set(A)
    shared = {x for x in A if not P[x]} - e - f
    E, F = sorted(shared | e), sorted(shared | f)
    assert counts(w["X"], E) == counts(w["X"], F)
    assert counts(w["X"], A) == w["A_d_original"]
    assert set(A) == set(E) | set(F) and not any(P[x] for x in F)
    return dict(E=E, F=F)


def run(X, N, original=False):
    R = isqrt(X)
    P = sieve(X+50000)
    primes = [p for p in range(3, R+1, 2) if P[p]]
    B = short(X, primes)
    U = range((X//4)*2+1, X+1, 2)
    A = [x for x in U if X//2 < N-x <= X and P[N-x]]
    record = dict(X=X, N=N, R=R, K=len(primes))
    cert = {}
    for name, table, center in [("true", A, N), ("odd", U, None)]:
        low, cert[name] = certify(X, P, primes, center)
        record[name] = {**low, **upper(X, P, primes, B, table)}
        assert low["lower"] <= record[name]["mu_rank"] <= len(primes)
    tables = dict(A=A, C=[x for x in A if not P[x]])
    if original:
        tables.update(witness(A, P))
        record["equal_divisors"] = [1, 1050]
    record["old"] = old_rough(X, P, A)
    record["tests"] = twist(X, P, primes, B, tables)
    return record, cert


if __name__ == "__main__":
    cases = [(1000000, 1648552, True), (262144, 413246), (4194304, 6291456)]
    data, certs = zip(*(run(*args) for args in cases))
    for name, obj in [("checks", data), ("certificates", certs)]:
        (HERE/(name+".json")).write_text(json.dumps(obj, ensure_ascii=False,
            indent=2 if name == "checks" else None)+"\n")
    print(json.dumps(data, ensure_ascii=False))
