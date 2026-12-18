"""One bi-infinite word, different origins. Print exact finite sumsets as JSON."""
import json
from math import isqrt


def bit(n, roots):
    # floor((2n+1)*sqrt(d)) is even precisely on the open first semicircle.
    m = 2*n + 1
    return int(2*sum((isqrt(m*m*d) % 2 == 0) == (m > 0) for d in roots) > len(roots))


def good(q, roots):
    # Sufficient exact test for ||q alpha||_inf <= q^(-1/3).
    c = 1
    while c**3 < q:
        c += 1
    for d in roots:
        a = isqrt(d*q*q)
        if (a*c + 1)**2 < d*q*q*c*c < ((a+1)*c - 1)**2:
            return False
    return True


def counts(word):
    # Kronecker substitution. word[0]=0, and every count is <= len(word).
    assert len(word) < 65536
    packed = int.from_bytes(b"".join(v.to_bytes(2, "little") for v in word), "little")
    data = (packed**2).to_bytes(4*len(word), "little")
    return [int.from_bytes(data[i:i+2], "little") for i in range(0, 2*len(word), 2)]


def compare(roots, shifts, limit):
    def make(q):
        return [0]+[bit(n-q, roots) for n in range(1, limit+1)]
    reference = make(0)
    rows = []
    for q in shifts:
        a = make(q)
        r = counts(a)
        h = 2*q-1
        assert h < limit
        if q:
            assert r[h] == 0 and a[q+1:] == reference[1:limit-q+1]
        for n in [2, 19, limit] + ([h-1, h, h+1] if q else []):
            assert sum(a[j]*a[n-j] for j in range(1, n)) == r[n]
        rows.append(dict(q=q, common_prefix=next((i-1 for i in range(1,limit+1)
                                                   if a[i] != reference[i]), limit),
                         missing=[n for n in range(2,limit+1) if r[n] == 0],
                         at_h_with_neighbours=r[h-1:h+2] if q else None,
                         reference_at_h=base[h] if q else None,
                         small_return_test=good(q, roots) if q else None))
        if not q:
            base = r
    return dict(roots=roots, limit=limit, rows=rows)


if __name__ == "__main__":
    other = (2, 5, 10)
    q = next(q for q in range(5000,20000) if good(q, other))
    print(json.dumps({
        "three": compare((2,3,6), (0,821,3911,11226), 45000),
        "other_field": compare(other, (0,q), 45000),
        "one": compare((2,), (0,3911), 45000)
    }, indent=2))
