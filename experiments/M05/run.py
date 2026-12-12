"""Fit a GF(2) transducer on M02, run it forward and splice the output into BQP."""
from hashlib import sha256
from itertools import combinations
from math import isqrt
from pathlib import Path
import json

HERE = Path(__file__).resolve().parent
TRAIN, LIMIT, PAIR_LIMIT = 4095, (1 << 21) - 1, 1 << 18


def teacher():
    b = [0] + list(map(int, (HERE.parent / 'M02/bits.txt').read_text().strip()))
    return [i for i in range(3, TRAIN + 1, 2) if b[i] + b[2*i] == 0]


def spray(tape, a, r):
    # Parity toggle at y^2+a*x^2, x>0, y>r*x. Only odd output cells exist.
    n = len(tape) - 1
    for x in range(1, isqrt(n // (a + r*r)) + 1):
        u = a*x*x
        start = r*x + 1
        start += (start + u + 1) % 2
        for y in range(start, isqrt(n-u) + 1, 2):
            tape[y*y + u] ^= 1


def edges(p, n, e, j):
    # Strictly forward edges. 0 freezes the corresponding iterator at 1.
    q = p
    while q <= n:
        if q != p:
            yield q
        if e:
            d = 3
            while (v := q * d**e) <= n:
                yield v
                d += 2
        if not j:
            break
        q *= p**j


def pack(tape):
    return int.from_bytes(tape[3::2], 'little')


def search():
    words = {}
    for a in range(-16, 17):
        for r in range(6):
            if a == 0 or a + r*r <= 0:
                continue
            t = bytearray(TRAIN + 1)
            spray(t, a, r)
            if pack(t):
                words[a, r] = pack(t)
    singles = {}
    for gene, word in words.items():
        singles.setdefault(word, []).append(gene)
    pairs = [(a, b, words[a] ^ words[b]) for a, b in combinations(words, 2)]
    labels = teacher()
    hits = []
    for e in range(7):
        for j in range(9):
            t = bytearray(TRAIN + 1)
            for p in labels:
                t[p] ^= 1
                for v in edges(p, TRAIN, e, j):
                    t[v] ^= 1
            w = pack(t)
            hits.extend((e, j, [a]) for a in singles.get(w, []))
            for a, b, v in pairs:
                if w == v:
                    hits.append((e, j, [a, b]))
                for c in singles.get(w ^ v, []):
                    if c > b:
                        hits.append((e, j, [a, b, c]))
    hits.sort(key=lambda h: (len(h[2]), sum(abs(a)+r for a, r in h[2]), h))
    return dict(fit=TRAIN, cells=len(t[3::2]), channels=len(words),
                kernels=7*9, solutions=hits, program=hits[0])


def generate(n, program):
    e, j, genes = program
    t = bytearray(n+1)
    for gene in genes:
        spray(t, *gene)
    return feedback(t, e, j)


def feedback(t, e, j):
    n = len(t)-1
    t[1] = 0
    if e or j:
        for p in range(3, n+1, 2):
            if t[p]:
                for v in edges(p, n, e, j):
                    t[v] ^= 1
    return t


def reference(n):
    t = bytearray(n+1)
    t[3::2] = bytes([1]) * ((n-1)//2)
    for p in range(3, isqrt(n)+1, 2):
        if t[p]:
            t[p*p::2*p] = bytes((n-p*p)//(2*p)+1)
    return t


def compare(t, ref):
    misses = [i for i in range(TRAIN+2, len(t), 2) if t[i] != ref[i]]
    return [len(misses), sum(t[i] for i in misses), misses[:6]]


def hyperbola(n):
    v = bytearray(n+1)
    for x in range(1, isqrt(n)+1, 2):
        for i in range(x*(x+2), n+1, 2*x):
            v[i] ^= 1
    return v


def shift_pairs(raw, ref, e, j):
    # Both 1*q and 5*(q//5) are present. The moved intervals never overlap.
    donors = range(4115, len(raw), 160)
    out = {}
    for mass in (1, 2):
        v = raw.copy()
        for q in donors:
            v[q] ^= mass % 2
            v[q-16] ^= mass % 2
        out[str(mass)] = dict(moves=len(donors), divisor_prefix_max=2*mass,
                              changed_input_cells=2*len(donors)*(mass % 2),
                              errors_fp_first=compare(feedback(v, e, j), ref))
    return out


def product(a, b):
    # Integer convolution truncated to len(a) coefficients.
    width = (min(sum(a)*max(b), sum(b)*max(a)).bit_length() + 7)//8 or 1
    def encode(row):
        return int.from_bytes(b''.join(v.to_bytes(width, 'little') for v in row), 'little')
    raw = (encode(a)*encode(b)).to_bytes(2*width*len(a), 'little')
    return [int.from_bytes(raw[i:i+width], 'little') for i in range(0, width*len(a), width)]


def correction(program, n, limit, a, b):
    e, j, _ = program
    prefix = generate(limit, program)
    delta = bytearray(n+1)
    for p in range(3, len(prefix), 2):
        if prefix[p]:
            for k in edges(p, n, e, j):
                delta[k] ^= 1
    return [[2*(x//2)+y for x, y in zip(z, delta[r:n:16])] for z, r in [(a, 3), (b, 11)]]


def splice(program, ref, n):
    # Use the integer source identity on N=16i+14.
    sigma, rho = [0]*(n//2+1), [0]*(n+1)
    for d in range(1, n//2+1, 2):
        for k in range(d, n//2+1, 2*d):
            sigma[k] += d
    for x in range(1, isqrt(n//2)+1, 2):
        u = 2*x*x
        for y in range(1, isqrt(n-u)+1, 2):
            rho[u+y*y] += 1
    base = [v//8 for v in sigma[7::8]]
    a, b = rho[3::16], rho[11::16]
    # The two lanes are 3 mod 8. No square lands here. For the selected
    # kernel, every strict edge into them has a source <= n/9.
    assert tuple(program[:2]) == (2, 1) and n % 16 == 0
    low = product([x%2 for x in a], [x%2 for x in b])
    def read(limit):
        c, d = correction(program, n, limit, a, b)
        mixed = [v-i-j for v, i, j in zip(base, product(c, b), product(a, d))]
        return mixed, [v+i for v, i in zip(mixed, product(c, d))]
    mixed, full = read(n//9)
    _, short = read(n//25)
    candidates = dict(base=base, low=low, mixed=mixed, short=short, full=full)
    actual = product(ref[3:n:16], ref[11:n:16])
    out = {}
    for flag in [0, 1]:
        ix = [i for i in range(len(base)) if ref[8*i+7] == flag]
        out[str(flag)] = dict(rows=len(ix), positive=sum(actual[i] > 0 for i in ix),
                              errors={k:sum(row[i] != actual[i] for i in ix)
                                      for k, row in candidates.items()},
                              negative_mixed=sum(mixed[i] < 0 for i in ix))
    return out


def main():
    fit = search()
    e, j, genes = fit['program']
    print('fit', {k:v for k,v in fit.items() if k!='solutions'}, len(fit['solutions']), flush=True)
    t = generate(LIMIT, fit['program'])
    ref = reference(LIMIT)
    test = {'limit': LIMIT, 'odd_test_cells': (LIMIT-TRAIN)//2,
            'errors_fp_first': {}, 'sha256_u8_0_to_limit': sha256(t).hexdigest()}
    test['fit_errors'] = sum(x != y for x, y in zip(t[:TRAIN+1], ref[:TRAIN+1]))
    test['solution_disagreements'] = [
        sum(x != y for x, y in zip(t, generate(LIMIT, other))) for other in fit['solutions'][1:]]
    for u, v in [(0, 0), (e, 0), (0, j), (e, j)]:
        obs = t if (u, v) == (e, j) else generate(LIMIT, (u, v, genes))
        test['errors_fp_first'][f'{u},{v}'] = compare(obs, ref)
        if (u, v) == (0, 0):
            raw = hyperbola(LIMIT)
            test['raw_vs_xy'] = sum(x != y for x, y in zip(obs, raw))
            test['shift_pairs'] = shift_pairs(raw, ref, e, j)
    test['pair_limit'] = PAIR_LIMIT
    test['prefix_limit'] = PAIR_LIMIT//9
    test['twice_prime'] = splice(fit['program'], ref, PAIR_LIMIT)
    print(test)
    for name, data in [('program', fit), ('test', test)]:
        (HERE/(name+'.json')).write_text(json.dumps(data, indent=2)+'\n')


if __name__ == '__main__':
    main()
