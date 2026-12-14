"""Measure the minimum-factor channel. Standard library only, one N at a time."""
from array import array
from math import ceil, log, isqrt, log2
from ring import sieve


def reference(last, bins=2048):
    """A'_k(u)=A_{k-1}(u-1)/(u-1). Composite Simpson on the active domain."""
    assert bins % 2 == 0
    row = [0.] * bins + [1.] * (bins*(last-1)+1)
    A = {1: [0.] + [1.] * last}
    for k in range(2, last):
        nxt = [0.] * len(row)
        start = (k-1)*bins
        val, prev = 0., row[start]/start
        for j in range(start+2, (last-1)*bins+1, 2):
            mid, term = row[j-1]/(j-1), row[j]/j
            nxt[j+bins-1] = val + (5*prev + 8*mid - term)/12
            val += (prev+4*mid+term)/3
            nxt[j+bins] = val
            prev = term
        A[k] = nxt[::bins]
        row = nxt
    return A


def singular(n):
    ans = 2 * 0.6601618158468696
    while n % 2 == 0:
        n //= 2
    for p in range(3, isqrt(n)+1, 2):
        if n % p == 0:
            ans *= (p-1)/(p-2)
            while n % p == 0:
                n //= p
    if n > 1:
        ans *= (n-1)/(n-2)
    return ans


def raw_counts(n, last, tag=None):
    """Segment sieve on both intervals. Leave the primary channel at k>=2."""
    assert 100 <= n < 2**32 and n % 2 == 0
    lo, hi = n//4+1, n//3
    prime = sieve(isqrt(n))
    primes = [p for p in range(2, len(prime)) if prime[p]]
    # p runs forwards. n-p runs backwards. 0 remaining marks a square divisor.
    size = hi-lo+1
    flags = bytearray(b'\1') * size
    remaining = array('I', range(n-lo, n-hi-1, -1))
    lpf = array('H', [0]) * size
    deg = bytearray(size)
    for q in primes:
        start = -lo % q
        if lo + start > q and start < size:
            flags[start::q] = bytes(1+(size-1-start)//q)
        # p is odd, so its complement is odd too.
        if q == 2:
            continue
        for j in range((n-lo) % q, size, q):
            if flags[j] and remaining[j]:
                if not lpf[j]:
                    lpf[j] = q
                remaining[j] //= q
                if remaining[j] % q == 0:
                    remaining[j] = 0
                deg[j] += 1
    weights = [[0.]*(last+1) for _ in range(last)]
    hits = [[0]*(last+1) for _ in range(last)]
    if tag is not None:
        # Half-open (1/5,1/4]. Equality q^4=N is impossible for even N>=100.
        for q in primes:
            if q**4 <= n < q**5:
                tag.observe(n, lo, flags, q, primes)
    held = 0.
    for j, ok in enumerate(flags):
        if not ok or not remaining[j]:
            continue
        p = lo+j
        k = deg[j] + int(remaining[j] != 1)
        w = log(p)*log(n-p)
        if k == 1:
            held += w
        elif k < last:
            a = lpf[j]
            # Exact q^u > N, integer cutoffs, no moving boundary from logs.
            u = max(k+1, int(log(n)/log(a)))
            while a**u <= n:
                u += 1
            if u <= last:
                weights[k][u] += w
                hits[k][u] += 1
    z = singular(n)*(n/12)
    for k in range(2, last):
        for u in range(k+1, last+1):
            hits[k][u] += hits[k][u-1]
            weights[k][u] += weights[k][u-1]
        weights[k] = [v/z for v in weights[k]]
    return weights, hits, held/z


def entropy(x, y):
    if x+y == 0:
        return None
    return -sum(t*log2(t) for t in (x/(x+y), y/(x+y)) if t)


class Tagged:
    def __init__(self, end):
        self.end = end
        self.table = [[0.]*(end+1) for _ in range(end)]
        self.count = [0]*end

    def observe(self, n, lo, flags, q, primes):
        for j in range((n-lo) % q, len(flags), q):
            if not flags[j]:
                continue
            p = lo+j
            r = (n-p)//q
            if r % q == 0:
                continue
            factors = []
            square = False
            for t in primes:
                if t*t > r:
                    break
                if r % t == 0:
                    r //= t
                    if r % t == 0:
                        square = True
                        break
                    factors.append(t)
            if square:
                continue
            if r > 1:
                factors.append(r)
            k = len(factors)
            if k >= self.end:
                continue
            self.count[k] += 1
            w = log(p)*log(n-p)
            for v in range(2, self.end+1):
                if q*factors[0]**v > n:
                    self.table[k][v] += w

    def read(self, n, A, m):
        base = singular(n)*(n/12)*log(4/3)
        C = [[x/base for x in row] for row in self.table]
        errors = [sum(abs(C[j][v]-m[j+1]*A[j][v]) for j in range(2, v))
                  for v in range(3, min(self.end,len(m)+1)+1)]
        return dict(interval_powers=['1/5','1/4'], v_from=3, v_through=self.end,
                    counts_by_j=self.count, held_out_H=round(C[1][-1],9),
                    C={j:[round(x,9) for x in C[j][3:]] for j in range(2,self.end)},
                    L1_through=len(errors)+2, L1_by_v=[round(x,9) for x in errors],
                    total_18=round(sum(row[18] for row in C),9))


def probes(C, tag, n, last):
    """A one-bit projection on high layers and thin semiprime bands."""
    assert last >= 24 and tag.end == 18
    base = singular(n)*n/12
    mass = sum(C[k][24] for k in range(3,19))
    semi = C[2][5]-C[2][4]
    assert abs(semi-tag.table[1][18]/base) < 1e-9
    marked = sum(row[18] for row in tag.table[2:])/base
    assert 0 <= marked <= 4*mass+1e-10
    bands = []
    for u in (4,6,8,10,12,14):
        h = ceil(u**.75)
        bands.append(dict(u=u,h=h,ratio=round((C[2][u+h]-C[2][u])/log((u+h-1)/(u-1)),9)))
    return dict(minimum_bins_3_to_24={k:{u:round(C[k][u],9) for u in range(3,25)
                                          if C[k][u]!=C[k][u-1]} for k in range(3,19)},
                semiprime_mass=round(semi,9), mass=round(mass,9),
                single_bit=None if not mass else round(marked/(4*mass),9),
                bands=bands)


def measure(n, A, end):
    tag = Tagged(18)
    last = max(24, 2*end)
    C, hits, hidden = raw_counts(n, last, tag)
    m = {k:C[k][2*k]/A[k][2*k] for k in range(2, end)}
    D = [sum(abs(C[k][u]-m[k]*A[k][u]) for k in range(2, u))
         for u in range(3, end+1)]
    h = entropy(m[2],m[3])
    return dict(N=n, u_from=3, u_through=end,
                C={k:[round(v,9) for v in C[k][3:end+1]] for k in m},
                calibrated={k:dict(hits=hits[k][2*k], m=round(m[k],9)) for k in m},
                bit_entropy_23=None if h is None else round(h,9),
                L1_by_u=[round(v,9) for v in D], sum_L1=round(sum(D),9),
                tagged=tag.read(n,A,m), probes=probes(C,tag,n,last), held_out_G=round(hidden,9))
