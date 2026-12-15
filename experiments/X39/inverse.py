"""Reconstruct the signed test from cofactor columns. Exhaustive small cases."""
from math import gcd, fsum
from pairs import json, short, sieve


def inverse_edges(n, columns):
    # The two dictionaries contain single-end values only. Reconstruct the
    # opposite address using the equation before reading either attached weight.
    for u, left in columns.items():
        for v, right in columns.items():
            g = gcd(u, v)
            if n % g:
                continue
            modulus = v // g
            residue = (n // g) * pow(u // g, -1, modulus) % modulus
            lo = (n // 4) // u + 1
            stop = (n - n // 4 - 1) // u + 1
            for a in range(lo + (residue - lo) % modulus, stop, modulus):
                b, remainder = divmod(n - a * u, v)
                assert remainder == 0
                if a in left and b in right:
                    yield a * u, b * v, g, left[a], right[b]


def compare(n, r):
    omega, mu = sieve(n)
    weights, _ = short(n, r, mu)
    columns, address = {}, {}
    for t in range(n // 4 + 1, n - n // 4):
        if omega[t] < 2:
            continue
        a = next(p for p in range(2, t) if t % p == 0)
        w = float(weights[t])
        # Discard numerical zeros in this small enumerator.
        if abs(w) < 1e-10:
            w = 0.0
        record = w, bool(omega[t] == 2 and a <= r)
        columns.setdefault(t // a, {})[a] = record
        address[t] = record

    def score(left, right):
        x, visible_x = left
        y, visible_y = right
        return x * y if (visible_x and visible_y) or x * y < 0 else 0.

    direct = {i: score(x, address[n-i]) for i,x in address.items()
              if n-i in address}
    decoded, common = {}, {}
    for i,j,g,x,y in inverse_edges(n, columns):
        assert i+j == n and i not in decoded
        decoded[i] = score(x,y)
        if g > 1 and decoded[i]:
            common[i] = g
    assert decoded == direct
    out = dict(N=n, R=r, ordered=len(decoded))
    for sign, name in [(1, 'credit'), (-1, 'debit')]:
        entries = {i: sign*x for i,x in decoded.items() if sign*x > 0}
        dropped = sorted(i for i in entries if i in common)
        out[name] = dict(count=len(entries), mass=round(fsum(entries.values()),10),
                         noncoprime=len(dropped),
                         lost=round(fsum(entries[i] for i in dropped),10))
        if dropped:
            i = dropped[0]
            out[name]['first'] = [i,n-i,common[i]]
    return out


if __name__ == '__main__':
    assert __debug__
    inputs = [(146,6)] + [(n,int(n**.45)) for n in (146,840,1504,2310,4096)]
    print(json.dumps([compare(n,r) for n,r in inputs],indent=1))
