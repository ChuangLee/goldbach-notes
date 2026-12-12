"""Finite degree-two relaxation for von Mangoldt, with target-blind row budgets."""
from dataclasses import dataclass
from decimal import Decimal, localcontext
from functools import lru_cache
import math

import numpy as np
from scipy import sparse
from scipy.special import gammaln

INF = float("inf")
LOG_SCALE = 10**8
TWIN_CONSTANT = 0.6601618158468696  # plotting normalization only


@lru_cache(maxsize=4)
def arithmetic(X):
    spf = np.arange(X + 1, dtype=int)
    for p in range(2, math.isqrt(X) + 1):
        if spf[p] == p:
            a = spf[p*p::p]
            np.minimum(a, p, out=a)
    base = np.zeros(X + 1, dtype=int)
    mu = np.ones(X + 1, dtype=int)
    liouville = np.ones(X + 1, dtype=int)
    for n in range(2, X + 1):
        p = spf[n]
        t = n // p
        liouville[n] = -liouville[t]
        mu[n] = 0 if t % p == 0 else -mu[t]
        if t == 1 or base[t] == p:
            base[n] = p
    logn = np.log(np.maximum(1, np.arange(X + 1)))
    mangoldt = logn[base]
    return spf, base, mu, liouville, logn, mangoldt


def divisors(n, spf):
    ds = [1]
    while n > 1:
        p = int(spf[n])
        initial = ds.copy()
        power = 1
        while n % p == 0:
            n //= p
            power *= p
            ds.extend(d * power for d in initial)
    return ds


@lru_cache(maxsize=None)
def ilog(p):
    # Decimal.ln is correctly rounded, ROUND_HALF_EVEN. Pad a full unit on both sides.
    with localcontext() as ctx:
        ctx.prec = 38
        mid = int(Decimal(p).ln() * LOG_SCALE)
    return mid


def ap_widths(X,q,phi):
    root=math.isqrt(X)+int(math.isqrt(X)**2<X)
    if 49<=X<=10**6:
        return 2*root, 2*root*(2*q-1).bit_length()
    if X<49:
        width=X+prefix_budget(X)
    elif q==2:
        width=prefix_budget(X)+X.bit_length()
    else:
        # Lee, Cor. 1.1 at x_0=exp(10), Table 1 (q <= floor(exp(10)) here).
        width=math.ceil((math.log(X)/(8*math.pi)+math.log(q)/(2*math.pi)+8)
                        *math.sqrt(X)*math.log(X))
    return width,phi*width


def check_budgets(X, Q, kind, verified_widths=None):
    """Integer enclosures, independent of the optimizer and of its fake-support masks."""
    _, base, mu, _, _, _ = arithmetic(X)
    n = np.arange(X + 1)
    nz = np.flatnonzero(base)
    logint = np.zeros(X + 1, dtype=np.int64)
    logint[nz] = [ilog(int(p)) for p in base[nz]]
    # Each nonzero log lies between (mid-1)/scale and (mid+2)/scale.
    ap_ratio = char_ratio = 0.
    for q in range(2, Q + 1):
        units = [a for a in range(q) if math.gcd(a, q) == 1]
        phi = len(units)
        sums = np.zeros(q, dtype=np.int64)
        counts = np.zeros(q, dtype=np.int64)
        np.add.at(sums, nz % q, logint[nz])
        np.add.at(counts, nz % q, 1)
        err = [abs(phi * int(sums[a]) - X * LOG_SCALE) + 2 * phi * int(counts[a])
               for a in units]
        denom = phi * LOG_SCALE
        ap_bound,char_bound=ap_widths(X,q,phi)
        if max(err) > denom * ap_bound or sum(err) > denom * char_bound:
            if q<=12:
                raise ValueError(f"unverified C2 budget at X={X}, q={q}")
            # Outside the uniformly checked table, retain a provable endpoint enclosure.
            ap_bound=max(ap_bound,(max(err)+denom-1)//denom)
            char_bound=max(char_bound,(sum(err)+denom-1)//denom)
        if verified_widths is not None:
            verified_widths[q]=(ap_bound,char_bound)
        ap_ratio = max(ap_ratio, max(err) / (denom * ap_bound))
        char_ratio = max(char_ratio, sum(err) / (denom * char_bound))
    i = n[1:] if kind == "gold" else n[1:-2]
    t = X + 1 - i if kind == "gold" else i + 2
    signed = int(np.dot(logint[i], mu[t]))
    error = 2 * int(np.count_nonzero(base[i] * mu[t]))
    den = 2 + X.bit_length() - 1
    ck = (4 * X + den - 1) // den
    # A finite row must be proved before use. If the proposed saving fails, widen the certified band.
    fallback = abs(signed) + error > ck * LOG_SCALE
    while (abs(signed)+error) > ck*LOG_SCALE:
        ck *= 2
    ck = min(ck, X+prefix_budget(X))
    return dict(ap_fraction=ap_ratio, char_fraction=char_ratio,
                ck_abs_upper=(abs(signed) + error) / LOG_SCALE,
                ck_bound=ck, ck_fallback=int(fallback))


def prefix_budget(y):
    if y == 0:
        return 0
    if y < 74:
        return 8
    return math.ceil(math.sqrt(y) * math.log(y)**2 / (8 * math.pi))


@lru_cache(maxsize=None)
def characters(q):
    """Extend every character along successive cyclic quotients of the unit group."""
    units = [n for n in range(1, q) if math.gcd(n, q) == 1]
    subgroup = [1]
    table = np.ones((1, 1), dtype=complex)
    for g in units:
        if g in subgroup:
            continue
        powers = [1]
        a = g
        while a not in subgroup:
            powers.append(a)
            a = a * g % q
        k = len(powers)
        angles = np.angle(table[:, subgroup.index(a)])[:, None] + 2*np.pi*np.arange(k)
        roots = np.exp(1j*angles/k)
        table = (table[:, None, None, :] *
                 roots[:, :, None, None]**np.arange(k)[None, None, :, None]).reshape(-1, k*len(subgroup))
        subgroup = [b * p % q for p in powers for b in subgroup]
    result = np.zeros((len(units), q), dtype=complex)
    result[:, subgroup] = table
    return result


@dataclass
class Row:
    stage: int
    name: str
    lin: np.ndarray
    quad: dict
    lo: float
    hi: float


class Library:
    """w and M are stored in coordinates x=w/U and Y_ij=M_ij/(U_i U_j)."""
    def __init__(self, N, Q, kind="gold", support="pp"):
        if N < 4 or N % 2 or not 1 <= Q <= min(22026,N-1):
            raise ValueError("use even N >= 4 and 1 <= Q <= min(22026,N-1)")
        self.N, self.X, self.Q = N, N - 1, Q
        self.kind, self.support = kind, support
        X = self.X
        spf, base, mu, parity, logn, truth = arithmetic(X)
        self.ap_rows = {}
        self.audit = check_budgets(X, Q, kind, self.ap_rows)
        # pp uses 2 log p at p^j. open uses 2 log n for every n >= 2.
        U = 2 * (truth if support in ("pp", "pp-even", "reflected") else logn)
        if support in ("even", "pp-even"):
            U = np.where(parity == 1, U, 0)
        if support == "reflected":
            ns = np.arange(X + 1)
            t = N-ns if kind == "gold" else ns+2
            allowed = (1 <= t) & (t <= X) & (base == ns) & (ns >= 2)
            allowed[allowed] &= parity[t[allowed]] == 1
            U = np.where(allowed, U, 0)
        if support not in ("pp", "open", "even", "pp-even", "reflected"):
            raise ValueError(support)
        self.nodes = np.flatnonzero(U)
        self.u = U[self.nodes]
        self.truth = truth[self.nodes] / self.u
        self.pos = np.full(X + 1, -1, dtype=int)
        self.pos[self.nodes] = np.arange(len(self.nodes))
        self.rows = []
        self.edges = {}
        self.all_i = np.arange(1, X + 1 if kind == "gold" else X - 1)
        self.all_t = N - self.all_i if kind == "gold" else self.all_i + 2
        for i, t in zip(self.all_i, self.all_t):
            self.add_pair(self.edges, i, t, 1)
        self.hl = 2*TWIN_CONSTANT*(N if kind == "gold" else X - 2)
        if kind == "gold":
            for p in divisors(N // 2, spf):
                if p > 2 and spf[p] == p:
                    self.hl *= (p - 1)/(p - 2)
        self.true_value = float(truth[self.all_i] @ truth[self.all_t])
        self.make_rows()

    def add_pair(self, entries, i, j, coef):
        a, b = self.pos[i], self.pos[j]
        if min(a, b) >= 0:
            if b < a:
                a, b = b, a
            key = (a, b)
            entries[key] = entries.get(key, 0) + coef

    def add(self, stage, name, lin, lo=-INF, hi=INF, quad=None):
        # Raw quadratics still have physical coefficients at this point.
        q = {} if quad is None else {ij: v*self.u[ij[0]]*self.u[ij[1]]
                                     for ij, v in quad.items() if v}
        self.rows.append(Row(stage, name, lin*self.u, q, lo, hi))

    def make_rows(self):
        X, N, Q = self.X, self.N, self.Q
        n = self.nodes
        spf, base, mu, _, logn, _ = arithmetic(X)
        one = np.ones(n.size)
        L = prefix_budget(X)
        self.add(1, "mass", one, X-L, X+L)
        for q in range(2, Q + 1):
            units = [a for a in range(q) if math.gcd(a,q) == 1]
            ap_bound,budget=self.ap_rows[q]
            for a in range(q):
                v = n % q == a
                if a in units:
                    m = X / len(units)
                    self.add(2, f"AP.{q}.{a}", v, m-ap_bound, m+ap_bound)
                else:
                    self.add(2, f"AP.{q}.{a}", v, hi=X.bit_length())
            for j, chi in enumerate(characters(q)):
                # Conjugates give the same rectangles. Retain one from each pair.
                nonreal = np.flatnonzero(abs(chi.imag) > 1e-10)
                if nonreal.size and chi.imag[nonreal[0]] < 0:
                    continue
                center = X if np.allclose(chi[units], 1) else 0
                self.add(2, f"chi.{q}.{j}.re", chi.real[n % q], center-budget, center+budget)
                if nonreal.size:
                    self.add(2, f"chi.{q}.{j}.im", chi.imag[n % q], -budget, budget)
        ends = {j*X//16 for j in range(1,17)} | {2**j for j in range(X.bit_length())}
        h = math.isqrt(X)
        for y in sorted(ends - {0}):
            if y != X:
                B = prefix_budget(y)
                self.add(3, f"prefix.{y}", n <= y, y-B, y+B)
            if y >= 2*h:
                l = y-h
                B = prefix_budget(y) + prefix_budget(l)
                # log binomial(y,h) >= psi(y)-psi(y-h) when h <= y-h.
                upper = min(h+B, gammaln(y+1)-gammaln(l+1)-gammaln(h+1))
                self.add(3, f"short.{l}.{y}", (l < n) & (n <= y), h-B, upper)
        self.R = R = max(3, math.isqrt(X))
        rho = mu[:R+1] * (1 - logn[:R+1]/math.log(R))
        ii, tt = self.all_i, self.all_t
        sieve_single = np.zeros(X+1)
        sieve_pair = np.zeros(ii.size)
        for d in range(1,R+1):
            if rho[d]:
                sieve_single[d::d] += rho[d]
                residues = np.arange(d)
                complement = N-residues if self.kind == "gold" else residues+2
                for a in residues[(residues*complement) % d == 0]:
                    sieve_pair[(a-1) % d::d] += rho[d]
        small = (base > 0) & (base <= R)
        bound_one = logn*(sieve_single**2 + small)
        bound_two = logn[ii]*logn[tt]*(sieve_pair**2 + (small[ii] | small[tt]))
        for side, (l,r) in enumerate(((0,X//2),(X//2,X))):
            mask = (ii > l) & (ii <= r)
            self.add(4, f"sieve.one.{side}", (n > l) & (n <= r), hi=sum(bound_one[l+1:r+1]))
            terms = {}
            for i,t in zip(ii[mask],tt[mask]):
                self.add_pair(terms, i, t, 1)
            self.add(4, f"sieve.pair.{side}", 0*one, hi=sum(bound_two[mask]), quad=terms)
        self.cut = max(2, math.isqrt(math.isqrt(X)))
        zero = np.zeros(n.size)
        for stage in (5,6):
            for side, (l,r) in enumerate(((0,X//2),(X//2,X))):
                lin, terms = zero.copy(), {}
                for i,t in zip(ii,tt):
                    pos = self.pos[i]
                    if pos < 0 or i <= l or i > r:
                        continue
                    ds = divisors(t, spf)
                    selected = [a for a in ds if a <= self.cut and mu[a]] if stage == 5 else [1]
                    for a in selected:
                        m = t//a
                        lin[pos] += mu[a]*logn[m]
                        for b in (ds if a == 1 else divisors(m,spf)):
                            self.add_pair(terms, i, b, -mu[a])
                self.add(stage, f"{'Vaughan' if stage == 5 else 'divisor'}.{side}",
                         lin, 0, 0, terms)
        t = N-n if self.kind == "gold" else np.minimum(X,n+2)
        v = mu[t]*(one if self.kind == "gold" else (n+2 <= X))
        ck = self.audit["ck_bound"]
        self.add(7, "CK", v, -ck, ck)
        self.add(8, "factorial", X//n, sum(logn), sum(logn))
        terms = {}
        for i in n[n <= math.isqrt(X)]:
            js = n[np.searchsorted(n,i):np.searchsorted(n,X//i,side="right")]
            for j in js:
                self.add_pair(terms, i, j, (1 if i == j else 2)*(X//(i*j)))
        rhs = float(logn @ logn)
        self.add(8, "Selberg.log2", (X//n)*logn[n], rhs, rhs, terms)
        self.rows.sort(key=lambda r:r.stage)

    def pack(self, k):
        rows = [r for r in self.rows if r.stage <= k]
        keys = sorted(set(self.edges).union(*(r.quad.keys() for r in rows)))
        keypos = {key:j for j,key in enumerate(keys)}
        selfsize = len(self.nodes)
        A = sparse.csr_matrix(np.stack([r.lin for r in rows]))
        rr, cc, vv = [], [], []
        for i,r in enumerate(rows):
            for key, value in r.quad.items():
                rr.append(i)
                cc.append(keypos[key])
                vv.append(value)
        B = sparse.csr_matrix((vv,(rr,cc)), shape=(len(rows),len(keys)))
        lo = np.array([r.lo for r in rows])
        hi = np.array([r.hi for r in rows])
        scales = np.maximum(1, np.maximum(np.where(np.isfinite(lo),abs(lo),0),
                                          np.where(np.isfinite(hi),abs(hi),0)))
        # Signed identities have zero RHS. Use a fixed N-scale, independent of truth.
        scales[(lo == 0) & (hi == 0)] = self.X*math.log(self.N)
        c = np.array([self.edges.get((a,b),0)*self.u[a]*self.u[b] for a,b in keys])
        indices = np.asarray(keys,dtype=int).reshape(-1,2)
        return Packed(rows, indices, A, B, lo, hi, scales, np.r_[np.zeros(selfsize),c])


@dataclass
class Packed:
    rows: list
    pairs: np.ndarray
    A: object
    B: object
    lo: np.ndarray
    hi: np.ndarray
    scales: np.ndarray
    cost: np.ndarray

    def values(self, x, y=None):
        a,b = self.pairs.T
        if y is None:
            y = x[a]*x[b]
        return self.A@x + self.B@y

    def violation(self, values):
        return np.maximum.reduce((self.lo-values, values-self.hi, np.zeros(len(values))))
