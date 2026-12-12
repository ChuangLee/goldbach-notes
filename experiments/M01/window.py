"""Replay an evolved rule on all rational cuts up to a given reduced height."""
import argparse
import json
from collections import Counter
from itertools import permutations
from math import gcd
from multiprocessing import Pool
from pathlib import Path

HERE = Path(__file__).resolve().parent


def compile_rule(meta):
    """Pick the shortest rule addressable by two nested cuts. Relabel the axes."""
    for rid, rule in sorted(enumerate(meta['model']['rules']), key=lambda r: len(r[1])):
        for order in permutations((1, 2, 4)):
            perm = [sum(1 << i for i, v in enumerate(order) if m & v) for m in range(8)]
            ops = {}
            for i, s in rule:
                a, b = (tuple(sorted(perm[v] for v in word)) for word in meta['ports'][i])
                if a > b:
                    a, b, s = b, a, -s
                ops[(a, b)] = s
            # Two anchors span the input, two subintervals allow early rejection.
            required = [((1,), (6,)), ((3,), (4,)), ((1,), (2,)), ((2,), (4,))]
            if all(key in ops for key in required):
                signs = [ops.pop(key) for key in required]
                return rid, signs, [(a, b, s) for (a, b), s in ops.items()]
    raise ValueError('no two-cut rule')


def rays(h):
    return [(a, d) for d in range(3, h+1) for a in range(1, (d+1)//2) if gcd(a, d) == 1]


def instances(job):
    h, signs, tail, start, stride = job
    ids = {(1, 2): 0}
    for i, (a, d) in enumerate(rays(h), 1):
        ids[a, d] = i
        ids[d-a, d] = -i
    pts = list(ids.items())
    out = set()
    for (a, d), left in pts[start::stride]:
        for (b, f), right in pts:
            # x=a/d < y=b/f. The parts are proportional to x, y-x, 1-y.
            u, v = a*f, b*d
            if v <= u:
                continue
            g = gcd(u, v)
            if v > h*g:
                continue
            w, t = v-u, d*f-u
            k = gcd(w, t)
            if t > h*k:
                continue
            row = [s*i for s, i in zip(signs, (left, right, ids[u//g, v//g], ids[w//k, t//k]))]
            xs = [0, u, w, v, d*f-v, d*f-w, t, d*f]
            for l, r, s in tail:
                num = den = 1
                for m in l:
                    num *= xs[m]
                for m in r:
                    den *= xs[m]
                g = gcd(num, den)
                if num+den > h*g:
                    break
                row.append(s*ids[num//g, (num+den)//g])
            else:
                # Sign and order do not affect a relation. Keep repetitions.
                row = tuple(sorted(i for i in row if i))
                if row:
                    out.add(min(row, tuple(-i for i in reversed(row))))
    return out


def coeffs(lut):
    """Recover a signed lift of a bilinear table, checking all 81 states."""
    m = tuple((0, 1, -1)[lut[i]] for i in (36, 12, 28, 4))
    # Unit probes select [x0*x1, x0*y1, y0*x1, y0*y1].
    from machine import table
    if list(table(m)) != lut or any((lut[9*x+y]+lut[9*y+x]) % 3
                                   for x in range(9) for y in range(9)):
        raise ValueError('expected an alternating bilinear table')
    return m


def accum(row, key, value):
    v = row.get(key, 0)+value
    if v:
        row[key] = v
    else:
        row.pop(key, None)


def features(cuts, h, m):
    # Each coordinate is a pair of independent, one-hot generator assignments.
    tags = [{} for _ in range(h+1)]
    for p in range(2, h+1):
        if tags[p]:
            continue
        k = p
        while k <= h:
            for j in range(k, h+1, k):
                accum(tags[j], p, 1)
            k *= p
    yield {}
    for a, d in cuts:
        x, y = dict(tags[a]), dict(tags[d-a])
        for p, c in tags[d].items():
            accum(x, p, -c)
            accum(y, p, -c)
        v = {}
        for (l, r), mul in zip(((x, x), (x, y), (y, x), (y, y)), m):
            if mul:
                for i, u in l.items():
                    for j, w in r.items():
                        if i > j:
                            accum(v, i*(h+1)+j, u*w*mul)
        yield v


def push(basis, data, q):
    row = {k: v % q for k, v in data.items() if v % q}
    while row:
        j = max(row)
        c = row[j]
        if j not in basis:
            inv = pow(c, -1, q)
            basis[j] = {k: v*inv % q for k, v in row.items()}
            return j
        for k, v in basis[j].items():
            z = (row.get(k, 0)-c*v) % q
            if z:
                row[k] = z
            else:
                row.pop(k, None)
    return None


def relations(rows, vectors):
    for row in rows:
        eq, test = {}, {}
        for i in row:
            s = 1 if i > 0 else -1
            accum(eq, abs(i), s)
            for k, v in vectors[abs(i)].items():
                accum(test, k, s*v)
        if test:
            raise ValueError(('signed lift failed', row, test))
        if eq:
            yield max(map(abs, row)), eq


def barcode(job):
    q, cuts, vectors, rels = job
    image, laws = {}, {}
    birth, death = set(), {}
    for i, v in enumerate(vectors[1:], 1):
        if push(image, v, q) is None:
            birth.add(i)
    for i, eq in rels:
        k = push(laws, eq, q)
        if k is not None:
            if k not in birth:
                raise ValueError('pivot outside kernel')
            death[k] = cuts[i-1][1]
    bars = [[*cuts[i-1], death.get(i)] for i in sorted(birth)
            if death.get(i) != cuts[i-1][1]]
    return dict(q=q, rank=len(image), generated=len(laws), bars=bars,
                jumps=dict(Counter(d for j, (_, d) in enumerate(cuts, 1) if j not in birth)))


def explore(meta, h, jobs, fields):
    rid, signs, tail = compile_rule(meta)
    m = coeffs(meta['model']['lut'])
    cuts = rays(h)
    vectors = list(features(cuts, h, m))
    with Pool(jobs) as pool:
        parts = pool.map(instances, [(h, signs, tail, i, jobs) for i in range(jobs)])
        rows = set().union(*parts)
        rels = sorted(relations(sorted(rows), vectors), key=lambda item: item[0])
        print('rule', rid, 'cuts', len(cuts), 'instances', len(rows), 'nonzero', len(rels), flush=True)
        records = pool.map(barcode, [(q, cuts, vectors, rels) for q in fields])
    return dict(height=h, rule=rid, cuts=len(cuts), instances=len(rows), nonzero=len(rels),
                records=records)


if __name__ == '__main__':
    parser = argparse.ArgumentParser()
    parser.add_argument('--height', type=int, default=256)
    parser.add_argument('--jobs', type=int, default=4)
    parser.add_argument('--output', type=Path)
    args = parser.parse_args()
    meta = json.loads((HERE / 'model.json').read_text())
    out = explore(meta, args.height, args.jobs, (3, 5, 7, 11, 13))
    for rec in out['records']:
        print(rec['q'], rec['rank'], rec['generated'], len(rec['bars']))
    if args.output:
        args.output.write_text(json.dumps(out, separators=(',', ':'))+'\n')
