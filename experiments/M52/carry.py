"""M52. Replay using only the standard library. All decisions use integers."""
from itertools import combinations
from math import comb, isqrt, lcm
from pathlib import Path
import json
import sys
import zlib

HERE = Path(__file__).resolve().parent
sys.path.insert(0, str(HERE.parent / 'M46'))
from run import records, sieve

N = 65536
NEIGHBOURS = (65528, 65542)
WIDTH = 13
PAIRS = list(combinations(range(WIDTH + 1), 2))


def moduli(n, least):
    """Count a repeated factor once for every power dividing the row."""
    root = isqrt(n)
    for q in range(isqrt(root) + 1, root + 1):
        if q % 2 and least[q] == q:
            d = q
            while d < n:
                yield d
                d *= q


def word(m, d, k):
    # Carry out of s+s in base d. First output occupies the high bit.
    s = m % d
    out = 0
    for _ in range(k):
        bit, s = divmod(2*s, d)
        out = 2*out + bit
    return out


def nearby(a):
    """Sum a_i a_j at distance one or two, once per unordered pair."""
    return sum(x*y for i, x in enumerate(a) for y in a[i+1:i+3])


def packet(m, ds, least, cubic):
    """Sum over d only AFTER taking products within a single (m,d)."""
    singles = [0]*(WIDTH + 1)
    pairs = [0]*len(PAIRS)
    triples = odd = 0
    by_prime = {}
    for d in ds:
        v = word(m, d, WIDTH + 1)
        assert v == ((m % d) << (WIDTH + 1)) // d
        b = [(v >> j) & 1 for j in range(WIDTH, -1, -1)]
        for i, bit in enumerate(b):
            singles[i] += bit
        for pos, (i, j) in enumerate(PAIRS):
            pairs[pos] += b[i]*b[j]
        h = (v >> 1).bit_count()
        triples += comb(h, 3)
        rev = word(-m, d, WIDTH)
        assert cubic[h] + cubic[rev.bit_count()] == 2*cubic[0]*(m % d == 0)
        odd += (cubic[h] - cubic[rev.bit_count()])//2
        lane = by_prime.setdefault(least[d], [0]*WIDTH)
        for i in range(WIDTH):
            lane[i] += ((rev >> (WIDTH-1-i)) & 1) - b[i]
    whole = list(map(sum, zip(*by_prime.values())))
    cross = nearby(whole) - sum(nearby(a) for a in by_prime.values())
    return singles, pairs, triples, odd, cross


def sample(n=N):
    """Sparse columns. The first two collections plus 'last' give all pairs."""
    least = sieve(n)
    ds = list(moduli(n, least))
    cubic = kernel(WIDTH, [3])
    base, last, triple, odd, cross, target = [], [], [], [], [], []
    names = {}
    for m, _, left, right in records(n, least):
        tags = [('d', d) for d in range(1, isqrt(n)+1) if m % d == 0]
        tags += [('L', left), ('R', right)]
        row = {names.setdefault(tag, len(names)): 1 for tag in tags}
        base.append(row)
        last.append({})
        triple.append(0)
        odd.append(0)
        cross.append(0)
        target.append(0 if left else 1-len(right))
        if left:
            continue
        assert sum(m % d == 0 for d in ds) == len(right)
        first, second, t, o, c = packet(m, ds, least, cubic)
        triple[-1], odd[-1], cross[-1] = t, o, c
        for i, x in enumerate(first):
            row[names.setdefault(('b', i), len(names))] = x
        for (i, j), x in zip(PAIRS, second, strict=True):
            if j == WIDTH:
                last[-1][i] = x
            else:
                row[names.setdefault(('bb', i, j), len(names))] = x
    return base, last, triple, odd, cross, target, len(names)


def dot(row, price):
    return sum(v*price[i] for i, v in row.items())


def audit(directory, number=N):
    base, last, triple, odd, cross, target, size = sample(number)
    n = len(target)
    den, delta = json.loads(zlib.decompress((directory/'change.z').read_bytes()))
    assert den > 0 and len(delta) == n and max(map(abs, delta)) <= den
    assert all(type(i) is int for i in [den, *delta])
    diff = [0]*size
    for row, change in zip(base, delta):
        for i, value in row.items():
            diff[i] += value*change
    assert not any(diff)
    assert sum(x*t for x, t in zip(delta, odd)) == 0
    if number in NEIGHBOURS:
        assert sum(x*t for x, t in zip(delta, cross)) == 0
        for i in range(WIDTH):
            assert sum(x*b.get(i, 0) for x, b in zip(delta, last)) == 0
    fake = sum((den+x)*s for x, s in zip(delta, target))
    drift = sum(x*t for x, t in zip(delta, triple))
    assert fake < 0 < sum(target) and drift
    assert 8*drift == comb(WIDTH, 3)*(fake-den*sum(target))

    # For |delta| <= 1 with matched tests, any integer prices give a lower bound.
    cert = json.loads((directory/'prices.json').read_text())
    scale = cert['scale']
    assert type(scale) is int and scale > 0
    bounds = {}
    for kind in ('extend', 'join', 'cross'):
        p = cert[kind]
        assert len(p) == size + (WIDTH if kind == 'extend' else 1)
        assert all(type(i) is int for i in p)
        extra = p[size:]
        err = 0
        scalar = cross if kind == 'cross' else triple
        for a, b, t, s in zip(base, last, scalar, target):
            pred = dot(a, p) + (dot(b, extra) if kind == 'extend' else extra[0]*t)
            err += abs(s*scale - pred)
        lower = scale*sum(target) - err
        if number == N or kind == 'join':
            assert lower > 0
        bounds[kind] = dict(extra=len(extra), error=err, lower=lower, scale=scale,
                            value=round(lower/scale, 7), extra_prices=extra)
    return dict(N=number, rows=n, moduli=len(list(moduli(number, sieve(number)))),
                old=size-(WIDTH+1)-comb(WIDTH, 2),
                single=WIDTH+1, pairs=comb(WIDTH, 2), unit=sum(target),
                fake=dict(num=fake, den=den, value=round(fake/den, 7),
                          preserves=['base', 'odd'] + (['cross', 'extend'] if number in NEIGHBOURS else []),
                          changed=sum(x != 0 for x in delta), triple_delta_num=drift),
                triple_unit=sum(triple), odd_unit=sum(odd), cross_unit=sum(cross),
                matched_bounds=bounds)


def kernel(k, orders):
    """Signed mean on sets of distinct positions, equal weight per order."""
    assert orders and all(0 < j <= k and j % 2 for j in orders)
    z = lcm(*(comb(k, j) for j in orders))
    table = []
    for h in range(k+1):
        row = 0
        for j in orders:
            coeff = sum((-1)**i*comb(h, i)*comb(k-h, j-i) for i in range(j+1))
            row += coeff*(z//comb(k, j))
        table.append(row)
    assert table[0] == len(orders)*z and table == [-x for x in reversed(table)]
    return table


def worst(noise, mass, cap):
    """Cost of assigning up to cap per row, using no reflected prime labels."""
    count, leftover = divmod(mass, cap)
    assert 0 <= mass <= cap*len(noise)
    return -cap*sum(noise[:count]) - (leftover*noise[count] if leftover else 0)


def transfer(n, k, orders):
    assert n % 2 == 0 and n >= 256
    least = sieve(n)
    ds = list(moduli(n, least))
    tab = kernel(k, orders)
    unit = tab[0]
    rows = []
    for m in range(3, n-1, 2):
        if least[m]**2 <= isqrt(n):
            continue
        # Evaluate the two orientations on the whole rough interval first.
        pos = neg = 0
        for d in ds:
            r = m % d
            pos += tab[((r << k)//d).bit_count()]
            neg += tab[(((-r % d) << k)//d).bit_count()]
        assert (pos-neg) % 2 == 0
        rows.append((m, pos, (pos-neg)//2))
    noise = sorted(v for _, _, v in rows)
    selected = [(m, t) for m, t, _ in rows if least[n-m] == n-m]
    mass = len(selected)
    total = sum(t for _, t in selected)
    cost = worst(noise, mass, 2)
    gap = unit*mass - total - cost
    # Direct divisibility is reserved for checking the bound.
    check = sum(1-sum(m % d == 0 for d in ds) for m, _ in selected)
    assert gap <= unit*check
    return dict(N=n, k=k, orders=orders, scale=unit, moduli=len(ds),
                pool=len(rows), mass=mass, signed_sum=total, cost=cost,
                lower=gap, value=round(gap/unit, 6), direct=check)


def replay(directory):
    fixed = [transfer(n, WIDTH, [5, 7]) for n in
             (16384, 32768, N, 65506, 65538, 131072, 262144)]
    return dict(fit=audit(directory/str(N)),
                neighbours=[audit(directory/str(n), n) for n in NEIGHBOURS],
                frozen=fixed)


if __name__ == '__main__':
    if len(sys.argv) > 1:
        print(json.dumps(transfer(int(sys.argv[1]), int(sys.argv[2]),
                                  list(map(int, sys.argv[3:])))))
    else:
        print(json.dumps(replay(HERE), indent=2))
