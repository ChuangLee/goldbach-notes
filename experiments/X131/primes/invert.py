"""Finite consistency tests for RECONSTRUCTION.md and MODULI.md.

Only the vector of relative gcd frequencies goes into read_atom().
The real logarithm is evaluated using its atanh expansion.
"""
from json import dumps
from math import gcd, isqrt, prod
from replay import sieve


def divisor_table(n):
    ds = sorted({z for d in range(1, isqrt(n)+1) if n % d == 0 for z in [d, n//d]})
    idx = {d:i for i, d in enumerate(ds)}
    mult = [[idx[gcd(a*b, n)] for a in ds] for b in ds]
    return ds, mult


def law(n, ds, mult, atoms):
    # Infinite geometric factors fold exactly when the gcd stabilizes.
    answer = [1.] + [0.]*(len(ds)-1)
    for c in atoms:
        if gcd(c, n) == 1:
            continue
        i = ds.index(gcd(c, n))
        u = 0
        probability = 1.
        old, answer = answer, [0.]*len(ds)
        while True:
            nxt = mult[u][i]
            weight = probability if nxt == u else probability*(1-1/c)
            for k, x in enumerate(old):
                answer[mult[u][k]] += weight*x
            if nxt == u:
                break
            probability /= c
            u = nxt
    assert abs(sum(answer)-1) < 1e-12
    return answer


def read_atom(mult, G):
    # Solve (I+G)X = G-I in the divisor algebra using its triangular matrix.
    n = len(G)
    H = G[:]
    H[0] += 1
    x = G[:]
    x[0] -= 1
    for i in range(n):
        diag = sum(h for h, k in zip(H, mult[i]) if k == i)
        x[i] /= diag
        for h, k in zip(H, mult[i]):
            if k > i:
                x[k] -= x[i]*h
    def times(v, w):
        y = [0.]*n
        for u, row in zip(v, mult):
            for z, k in zip(w, row):
                y[k] += u*z
        return y
    xx = times(x,x)
    v = x[:]
    t = 0.
    for i in range(256):
        t += 2*v[-1]/(2*i+1)
        v = times(v, xx)
        if max(map(abs, v)) < 1e-18:
            return t
    raise ArithmeticError("atanh truncation")


def direct(n, atoms):
    answer = 0.
    for c in atoms:
        if gcd(c, n) == 1:
            continue
        power = 1
        for k in range(1, 100):
            power *= c
            if power % n == 0:
                answer += 1/(k*power)
    return n*answer


def main():
    moduli = list(range(2, 257)) + [23**2, 23*29, 2*23*29, 23**2*29]
    # For p | n all true-prime factors are at most 256 in this list.
    P = {p for p, yes in enumerate(sieve(256)) if yes}
    tests = [([], []), ([11,13], [22,26]), ([13,17,19], [26,34,38]),
             ([23,29], [23*29,23**2*29]), ([13], [])]
    out = []
    for gone, added in tests:
        C = (P-set(gone)) | set(added)
        touched = set(gone) | {p for p in P if any(d % p == 0 for d in added)}
        delta = prod(1-1/q for q in gone)/prod(1-1/d for d in added)
        assert delta >= .9
        findings = []
        largest_error = 0.
        for n in moduli:
            ds, mult = divisor_table(n)
            G = law(n, ds, mult, C)
            z = n*read_atom(mult, G)
            diff = abs(z-direct(n, C))
            assert diff < 1e-9, (n, z, diff)
            largest_error = max(largest_error, diff)
            assert z >= 1-1e-9 if n in C else z < .984
            u = law(n, ds, mult, P)
            assert (max(abs(a-b) for a,b in zip(u,G)) > 1e-10) == any(n % p == 0 for p in touched)
            findings.append([n, round(z, 12)])
        out.append(dict(gone=gone, added=added, bad_primes=sorted(touched), tests=len(moduli),
                        density=round(delta,12), absent_max=max(z for n,z in findings if n not in C),
                        present_min=min(z for n,z in findings if n in C),
                        direct_agreement_1e9=largest_error<1e-9,
                        actual_recovered=[n for n,z in findings if z >= 1-1e-9],
                        selected=[row for row in findings if row[0] in [2,4,11,13,22,26,23*29,23**2*29]]))
    return out


if __name__ == "__main__":
    print(dumps(main(), sort_keys=True, separators=(",",":")))
