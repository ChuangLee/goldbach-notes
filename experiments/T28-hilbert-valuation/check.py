"""Reproduce the exact comparisons. Requires Python 3 and PARI/GP on PATH."""
import ast
import csv
import gzip
import io
import itertools as it
import math
import random
import subprocess
from collections import Counter
from functools import lru_cache
from pathlib import Path

HERE = Path(__file__).resolve().parent
SEED = 2814067


def vp_unit(a, p):
    """p-adic valuation and the signed integer unit part, for nonzero a."""
    v = 0
    while a % p == 0:
        a //= p
        v += 1
    return v, a


def det_int(rows):
    a = [list(row) for row in rows]
    prev = sign = 1
    for i in range(len(a) - 1):
        pivot = next((j for j in range(i, len(a)) if a[j][i]), None)
        if pivot is None:
            return 0
        if pivot != i:
            a[i], a[pivot] = a[pivot], a[i]
            sign *= -1
        for j in range(i + 1, len(a)):
            for h in range(i + 1, len(a)):
                a[j][h] = (a[i][i]*a[j][h] - a[j][i]*a[i][h]) // prev
        prev = a[i][i]
    return sign * a[-1][-1]


def monomial(x, a):
    return math.prod(z**j for z, j in zip(x, a))


@lru_cache(maxsize=None)
def powers(p, d):
    return tuple(sorted(it.product(range(p), repeat=d), key=lambda a: (sum(a), a)))


@lru_cache(maxsize=512)
def hilbert(p, points):
    pivots = {}
    counts = []
    selected = []
    for degree, group in it.groupby(powers(p, len(points[0])), key=sum):
        for a in group:
            col = [monomial(x, a) % p for x in points]
            for i in range(len(points)):
                t = col[i]
                if not t:
                    continue
                if i not in pivots:
                    inv = pow(t, -1, p)
                    pivots[i] = [v * inv % p for v in col]
                    selected.append(a)
                    break
                col[i:] = [(v - t*b) % p for v, b in zip(col[i:], pivots[i][i:])]
        counts.append(len(pivots))
        if counts[-1] == len(points):
            return tuple(counts), tuple(selected)
    raise ArithmeticError("evaluation rank incomplete")


@lru_cache(maxsize=512)
def geometry(p, points):
    """Row reduction over Z_(p), retaining the initial forms of the Fourier rows."""
    h, _ = hilbert(p, points)
    tau = len(h) - 1
    w = sum(len(points) - n for n in h)
    inds = [a for a in powers(p, len(points[0])) if sum(a) <= tau]
    deg = [sum(a) for a in inds]
    rows = [[math.prod(math.comb(xj, aj) for xj, aj in zip(x, a)) for a in inds] for x in points]
    transform_det = 1
    forms = []
    weight = 0
    for i in range(len(rows)):
        cost, row, col = min((m + (p-1)*vp_unit(v, p)[0], j, c)
                             for j in range(i, len(rows))
                             for c, (m, v) in enumerate(zip(deg, rows[j])) if v)
        if i != row:
            rows[i], rows[row] = rows[row], rows[i]
            transform_det *= -1
        weight += cost
        form = []
        for a, m, value in zip(inds, deg, rows[i]):
            if value:
                q, unit = vp_unit(value, p)
                if m + (p-1)*q == cost:
                    form.append((a, (-1)**q * unit % p))
        forms.append(form)
        pivot = rows[i][col]
        for j in range(i+1, len(rows)):
            b = rows[j][col]
            if not b:
                continue
            g = math.gcd(pivot, b)
            mult = pivot // g
            rows[j] = [mult*x - (b//g)*y for x, y in zip(rows[j], rows[i])]
            _, common_unit = vp_unit(math.gcd(*rows[j]), p)
            rows[j] = [x//common_unit for x in rows[j]]
            transform_det = transform_det * mult * pow(common_unit, -1, p) % p
    return h, w, weight, forms, pow(transform_det, -1, p)


def leading(p, forms, scale, other):
    matrix = [[sum(c*monomial(y, a) for a, c in f) % p for y in other] for f in forms]
    return det_int(matrix) * scale % p


@lru_cache(maxsize=512)
def pure_forms(p, points):
    """Compute (7) at the marginal weight using the dual of an F_p evaluation basis."""
    h, selected = hilbert(p, points)
    k = len(points)
    evaluation = [[monomial(x, a) % p for a in selected] for x in points]
    scale = det_int(evaluation) % p
    work = [row + [int(i == j) for j in range(k)] for i, row in enumerate(evaluation)]
    for i in range(k):
        j = next(j for j in range(i,k) if work[j][i])
        work[i], work[j] = work[j], work[i]
        inv = pow(work[i][i], -1, p)
        work[i] = [v * inv % p for v in work[i]]
        for j in range(k):
            if j != i and work[j][i]:
                factor = work[j][i]
                work[j] = [(v - factor*b) % p for v,b in zip(work[j],work[i])]
    forms = [[] for _ in points]
    for a in powers(p, len(points[0])):
        deg = sum(a)
        if deg >= len(h):
            break
        col = [monomial(x,a) for x in points]
        denominator = math.prod(math.factorial(m) for m in a)
        for i, pivot in enumerate(selected):
            if sum(pivot) == deg:
                c = sum(x*y for x,y in zip(work[i][k:], col)) * pow(denominator,-1,p) % p
                if c:
                    forms[i].append((a,c))
    return forms, scale


def matching_formula(p, r, s):
    # Kronecker substitution. Each signed coefficient lies between -k! and k!.
    base = 1 << (2*math.factorial(len(r))).bit_length()
    vals = [base**j for j in range(p)]
    packed = det_int([[vals[sum(a*b for a, b in zip(x, y)) % p] for y in s] for x in r])
    counts = [0]*p
    j = 0
    while packed:
        digit = packed % base
        if digit > base//2:
            digit -= base
        counts[j % p] += digit
        packed = (packed - digit)//base
        j += 1
    e = p - 1
    candidates = []
    for i in range(e):
        b = sum(math.comb(j, i)*(counts[j] - counts[e]) for j in range(i, e))
        if b:
            q, unit = vp_unit(b, p)
            candidates.append((i + e*q, (-1)**q * unit % p))
    return min(candidates, default=(-1, 0))


GP = """ck(p,R,S)={my(z=Mod(x,polcyclo(p)),A=R*S~,k=matsize(R)[1],D=matdet(matrix(k,k,i,j,z^(A[i,j]%p))),v);if(!D,return([-1,0]));v=valuation(norm(D),p);[v,lift(Mod(subst(lift(D/(z-1)^v),x,1),p))]};"""
def gp_matrix(x):
    return '[' + ';'.join(','.join(map(str, row)) for row in x) + ']'


def oracle(batch):
    requests = [GP]
    for _, p, _, _, r, s in batch:
        requests.append(f'print(ck({p},{gp_matrix(r)},{gp_matrix(s)}))')
    res = subprocess.run(['gp', '-fq', '-s', '256M'], input='\n'.join(requests)+'\n',
                         text=True, capture_output=True, check=True, cwd=HERE)
    if res.stderr.strip():
        raise RuntimeError(res.stderr)
    out = [tuple(ast.literal_eval(line)) for line in res.stdout.splitlines()]
    assert len(out) == len(batch)
    return out


def ordered(x):
    return tuple(sorted(x))


@lru_cache(maxsize=None)
def space(p, d):
    return tuple(it.product(range(p), repeat=d))


def embed(rng, p, d, points):
    vectors = space(p, d)
    nonzero = vectors[1:]
    u = rng.choice(nonzero)
    multiples = {tuple(i*z % p for z in u) for i in range(p)}
    v = rng.choice([x for x in nonzero if x not in multiples])
    a = rng.choice(vectors)
    return ordered(tuple((z + h*b + k*c) % p for z, b, c in zip(a, u, v)) for h, k in points)


def sample(rng, p, d, k, kind):
    if kind == 'uniform':
        return ordered(rng.sample(space(p, d), k))
    if kind in ('line', 'line-coset'):
        assert kind != 'line-coset' or k == p
        coords = [(t, 0) for t in rng.sample(range(p), k)]
    elif kind == 'parabola':
        coords = [(t, t*t % p) for t in rng.sample(range(p), k)]
    elif kind in ('grid', 'axis-grid', 'punctured-grid'):
        n = (k+1)//2
        coords = list(it.product(rng.sample(range(p), 2), rng.sample(range(p), n)))
        if kind == 'punctured-grid':
            coords.pop(rng.randrange(len(coords)))
        if kind == 'axis-grid':
            tail = tuple(rng.randrange(p) for _ in range(d-2))
            return ordered((x,y) + tail for x,y in coords)
    elif kind == 'plane-coset':
        coords = space(p, 2)
    else:
        raise ValueError(kind)
    assert len(coords) == k
    return embed(rng, p, d, coords)


def boolean_example():
    blocks = [3 << (2*i) for i in range(3)]
    def bits(x):
        return tuple((x >> i) & 1 for i in range(6))
    r = [x for x in range(64) if sum(x & b == b for b in blocks) % 2 == 0]
    s = {x for x in range(64) if all(x & b != b for b in blocks)} | set(blocks)
    s.update(blocks[(j+1) % 3] | (1 << (2*j+a)) for j in range(3) for a in range(2))
    return ordered(map(bits, r)), ordered(map(bits, s))


def cases():
    rng = random.Random(SEED)
    for p in (5, 7, 11):
        for d in (2, 3):
            for k in (4, 6, p):
                if k > p:
                    continue
                kinds = (('uniform', 'line-coset', 'parabola', 'punctured-grid') if k == p else
                         ('uniform', 'line', 'parabola', 'grid'))
                for a, b in it.product(kinds, repeat=2):
                    for _ in range(8):
                        yield 'cross', p, a, b, sample(rng,p,d,k,a), sample(rng,p,d,k,b)
    # Large interpolation degrees and both sides degenerate.
    for p in (3, 5):
        d = 3
        for a, b in it.product(('uniform','plane-coset'), repeat=2):
            for _ in range(3):
                yield 'planes', p, a, b, sample(rng,p,d,p*p,a), sample(rng,p,d,p*p,b)
        for d in (2,3):
            cloud = space(p,d)
            plane = space(p,2)
            quadric = [x for x in cloud if sum(t*t for t in x) % p == 1]
            for _ in range(4):
                coords = rng.sample(plane, min(len(plane)-1, 2*p+1))
                r = embed(rng,p,d,coords)
                s = embed(rng,p,d,coords)
                yield 'dense', p, 'plane-subset', 'plane-subset', r, s
                yield 'dense', p, 'quadric', 'uniform', ordered(quadric), ordered(rng.sample(cloud,len(quadric)))
    sets = list(it.combinations(space(3,2), 3))
    for r, s in it.product(sets, repeat=2):
        yield 'exhaustive', 3, 'all', 'all', r, s
    for p in (3,5,7):
        r = ordered([(0,0,0),(1,0,0),(0,1,0)])
        for label,s in [('same',r), ('lifted-line', [(t,2*t%p,t*t%p) for t in range(3)]),
                        ('orthogonal', [(t,0,t*t%p) for t in range(3)])]:
            yield 'same-h', p, 'triangle', label, r, ordered(s)
    for p in (5,7,11):
        k = 4 if p == 5 else 6
        for d in (2,3):
            for other in ('axis-grid','uniform','line','parabola'):
                r = sample(rng,p,d,k,'axis-grid')
                s = sample(rng,p,d,k,other)
                yield 'axis-grids', p, 'axis-grid', other, r, s
                if other != 'axis-grid':
                    yield 'axis-grids', p, other, 'axis-grid', s, r
    r,s = boolean_example()
    yield 'counterexample', 2, 'quadric', 'lower-set', r, s
    yield 'counterexample', 2, 'lower-set', 'quadric', s, r
    for old,new in ((0,15),(13,61)):
        def bits(n):
            return tuple(n >> i & 1 for i in range(6))
        changed = ordered((set(s) - {bits(old)}) | {bits(new)})
        yield 'unit-stress', 2, 'quadric', f'swap-{old}-{new}', r, changed
    even = ordered(x for x in space(2,3) if sum(x) % 2 == 0)
    simple = ordered(x for x in space(2,3) if sum(x) <= 1)
    yield 'unit-stress', 2, 'even-plane', 'simplex', even, simple


HEADER = ('panel p d k row_family col_family R S hR hS wR wS uR uS '
          'left_initial right_initial pure_at_wR pure_at_wS '
          'matching_v norm_v matching_unit norm_unit').split()
def encode(points):
    return '|'.join(','.join(map(str, x)) for x in points)


def main():
    stats = Counter()
    dest = HERE / 'comparisons.tsv.gz'
    with dest.open('wb') as raw, gzip.GzipFile(filename='',mode='wb',fileobj=raw,mtime=0) as zipped:
        with io.TextIOWrapper(zipped,encoding='utf-8',newline='') as stream:
            out = csv.writer(stream,delimiter='\t',lineterminator='\n')
            out.writerow(HEADER)
            for batch in it.batched(cases(), 64):
                for case, truth in zip(batch, oracle(batch),strict=True):
                    panel,p,a,b,r,s = case
                    assert len(r) == len(set(r)) == len(s) == len(set(s))
                    row, col = geometry(p,r), geometry(p,s)
                    hr,wr,ur = row[:3]
                    hs,ws,us = col[:3]
                    predicted = matching_formula(p,r,s)
                    left, right = leading(p,*row[3:],s), leading(p,*col[3:],r)
                    pure_r = leading(p,*pure_forms(p,r),s)
                    pure_s = leading(p,*pure_forms(p,s),r)
                    val,unit = truth
                    assert predicted == truth, (case,predicted,truth)
                    for w,u,h,initial,pure in [(wr,ur,hr,left,pure_r),(ws,us,hs,right,pure_s)]:
                        assert (val == -1 or val >= u) and initial == (unit if val == u else 0)
                        assert u <= w and (len(h)-1 > p or u == w)
                        if len(h)-1 < p:
                            assert pure == initial
                    vstr = 'inf' if val == -1 else val
                    out.writerow((panel,p,len(r[0]),len(r),a,b,encode(r),encode(s),
                                  ','.join(map(str,hr)),','.join(map(str,hs)),wr,ws,ur,us,
                                  left,right,pure_r,pure_s,
                                  'inf' if predicted[0] == -1 else predicted[0],vstr,predicted[1],unit))
                    status = ('zero' if val == -1 else 'below' if val < max(wr,ws) else
                              'equal' if val == max(wr,ws) else 'above')
                    stats[panel,status] += 1
    for key,count in sorted(stats.items()):
        print(*key,count)


if __name__ == '__main__':
    main()
