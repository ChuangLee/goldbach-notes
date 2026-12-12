#!/usr/bin/env python3
"""V2 reproduction. At N=65536 the 32N real FFT holds <100 MiB of arrays
including work space. The main fit holds at most 144 by pi(N) doubles (<8 MiB).
The supplementary L1 fit batches sparse residue cuts on the small tape.
Peak estimate including SciPy/HiGHS <550 MiB. One process, one BLAS thread.
Run through the project's tools/run-limited.sh -m 2. `verify` reads only.
"""
import os
import sys
from pathlib import Path

sys.dont_write_bytecode = True
for variable in ("OPENBLAS_NUM_THREADS", "OMP_NUM_THREADS", "MKL_NUM_THREADS",
                 "BLIS_NUM_THREADS", "NUMEXPR_NUM_THREADS"):
    os.environ[variable] = "1"

import argparse
import json
import math
from functools import lru_cache
from itertools import product as digit_words

import numpy as np
from scipy.fft import irfft, next_fast_len, rfft
from scipy.optimize import linprog
from scipy import sparse


ROOT = Path(__file__).resolve().parent
SIZES = (4096, 16384, 65536)


def product(*parts):
    dest = ROOT.joinpath(*parts)
    if not dest.is_absolute() or dest.resolve() != dest or ROOT not in dest.parents:
        raise ValueError(f"output path {dest}")
    if not dest.parent.is_dir():
        raise ValueError(f"missing product directory {dest.parent}")
    return dest


def primes(n):
    sieve = np.ones(n + 1, bool)
    sieve[:3] = False
    sieve[4::2] = False
    for v in range(3, math.isqrt(n) + 1, 2):
        if sieve[v]:
            sieve[v * v::2 * v] = False
    return np.flatnonzero(sieve).astype(np.int32)


def support(n, p, k, seed, run_length=1, extend=True, cycle=False):
    """Rotations of (+^r,0,-^r,0). At each seam the phase steps 0,-1,-2."""
    rng = np.random.default_rng(seed)
    middle = (n - k + 1) // 2
    t = np.abs(p - middle)
    d = 2 * run_length + 2
    steps = d // 2
    offset = int(rng.integers(k))
    cell = (t + offset) // k
    word, pos = np.divmod(cell, d)
    group, step = np.divmod(word, steps)
    anchors = rng.integers(d, size=int(group.max()) + 2)
    if cycle:
        anchors[:] = anchors[0]
    distance = (anchors[group] - anchors[group + 1]) % d
    phase = anchors[group] - np.minimum(2 * step, distance)
    typ = (pos + phase) % d
    chosen = (2 * t > k) & (((p < middle) & (typ < run_length)) |
                             ((p > middle) & (typ > run_length) & (typ < d - 1)))
    if extend:
        # A prime may also fill a guard cell when its entire reflected window is empty.
        used = np.zeros(n + 1, bool)
        used[p[chosen]] = True
        low = n - 2 * k + 2
        for i in rng.permutation(np.flatnonzero(~chosen)):
            v = int(p[i])
            if not (low <= 2 * v <= n) and not used[max(0, low-v):n-v+1].any():
                chosen[i] = used[v] = True
    return chosen


def smooth_world(n, p, k, run_length, anchors):
    """Analytic family with enumerable base-d anchor digits.
    Raw guard width 3k, box average over k consecutive integer translates.
    Return f on the supplied prime chunk.
    """
    if not len(p):
        return np.empty(0)
    d = 2*run_length + 2
    middle = (n - k + 1) // 2
    t = np.abs(p - middle)
    u = np.asarray(anchors)
    cell, offset = np.divmod(t, 3*k)
    if len(u) < int(((cell.max()+1)//d)//(d//2))+2 or np.any((u < 0) | (u >= d)):
        raise ValueError("one base-d digit at each superblock boundary")
    def selected(c):
        word, pos = np.divmod(c, d)
        group, step = np.divmod(word, d//2)
        phase = u[group] - np.minimum(2*step, (u[group]-u[group+1]) % d)
        typ = (pos+phase) % d
        return (((p < middle) & (typ < run_length)) |
                ((p > middle) & (typ > run_length) & (typ < d-1)))
    first = np.minimum(k, 3*k-offset)
    return (d/run_length/k) * (2*t > k) * (first*selected(cell) + (k-first)*selected(cell+1))


def first_smooth(n, k, cap, accept=None, *, h0=1, cv=1., cf=1.):
    """Deterministic selector for the analytic family, in lexicographic anchor order.

    accept(values) can override the default convex data. values takes prime chunks.
    Above the three benchmark sizes, the default reference oracle streams all rows.
    Its finite exhaustive search prioritizes memory over runtime.
    """
    if not (n >= 6 and n % 2 == 0 and 1 <= k <= n//2 and cap > 2):
        raise ValueError("even N, 1 <= k <= N/2, cap > 2")
    if not 1 <= h0 <= n or min(cv,cf) <= 0:
        raise ValueError("positive theorem constants and 1 <= H0 <= N")
    if accept is None:
        if n <= max(SIZES):
            p = primes(n)
            accept = lambda values: unit_test(n,p,values(p),h0,cv,cf)
        else:
            accept = lambda values: streamed_test(n,values,h0,cv,cf)
    r = 1
    while 2 + 2/r > cap:
        r = 2*r + 1
    d = 2*r + 2
    middle = (n-k+1)//2
    last_cell = max(middle, n-middle)//(3*k) + 1
    count = (last_cell//d)//(d//2)+2
    for anchors in digit_words(range(d), repeat=count):
        def values(p, u=anchors):
            return smooth_world(n, np.asarray(p, dtype=np.int64), k, r, u)
        if accept(values):
            return r, anchors
    return None


def unit_test(n, p, w, h0, cv, cf):
    if progression_intervals(n,p,w)[0] > 1:
        return False
    if variance(prefix_error(n,p,w))[h0-1:].max() > cv:
        return False
    return fourier(n,p,w)[1] <= cf


def streamed_test(n, values, h0, cv, cf):
    """Finite reference predicate for the analytic selector. Two 32768-site slabs
    and the sieving primes up to sqrt(N) suffice. The Fourier enclosure loses
    O(1/log N) relative tolerance. All positive fixed slack is resolved eventually.
    """
    block_size = 32768
    base_primes = primes(math.isqrt(n))
    ell = math.log(n)

    def segments(left,right):
        for a in range(left,right+1,block_size):
            yield a,min(right,a+block_size-1)

    def segment(left,right):
        first = max(3,left|1)
        odd = np.arange(first,right+1,2,dtype=np.int64)
        take = np.ones(len(odd),bool)
        for pp in base_primes:
            q = int(pp)
            if q*q > right:
                break
            start = max(q*q,((first+q-1)//q)*q)
            if start % 2 == 0:
                start += q
            take[(start-first)//2::q] = False
        p = odd[take]
        return p,values(p)

    def masses(left,right):
        p,f = segment(left,right)
        tape = np.zeros(right-left+1)
        tape[p-left] = f*np.log(p)
        return tape

    unit = linear_units(n)
    for q in range(1,math.floor(math.sqrt(n)*ell)+1):
        for a in range(q):
            last = lo = hi = 0.
            for left,right in segments(1,n):
                p,f = segment(left,right)
                part = last+np.cumsum((f-1)[p%q == a])
                if part.size:
                    last = float(part[-1])
                    lo,hi = min(lo,float(part.min())),max(hi,float(part.max()))
                    if hi-lo > unit:
                        return False
    mass = sum(masses(a,b).sum() for a,b in segments(1,n))
    for h in range(h0,n+1):
        gap = sum(masses(a,b).sum() for a,b in segments(1,h))-h
        energy = gap*gap
        bound = cv*n*h*ell**2
        for a,b in segments(1,n-h):
            sample = gap+np.cumsum(masses(a+h,b+h)-masses(a,b))
            energy += sample@sample
            gap = sample[-1]
            if energy > bound:
                return False
        if energy > bound:
            return False
    unit = cf*math.sqrt(n)*ell**2
    for q in range(1,math.ceil(((mass+n)/unit)**2)+1):
        c = arith(q)
        total = mass+n*abs(c)
        reach = (total/unit)**2/q-1
        if reach <= 0:
            continue
        step = min(1.,unit*math.sqrt(q)/(2*math.pi*total))/ell
        bins = max(1,math.ceil(2*reach/step))
        width = 2*reach/bins
        for a in range(q//2+1):
            if math.gcd(a,q) != 1:
                continue
            for j in range(bins):
                t = (j+.5)*width-reach
                beta = t/n
                value = 0j
                for left,right in segments(1,n):
                    p,f = segment(left,right)
                    value += np.dot(f*np.log(p),np.exp(2j*np.pi*(a/q+beta)*p))
                b = beta-round(beta)
                discrete = n*np.sinc(n*b)/np.sinc(b)*np.exp(1j*np.pi*(n+1)*b)
                integral = n*np.sinc(t)*np.exp(1j*np.pi*t)
                error = max(abs(value-c*discrete),abs(value-c*integral))
                near = max(0.,abs(t)-width/2)
                if error+math.pi*total*width > unit*math.sqrt(q*(1+near)):
                    return False
    return True


def balanced_weights(chosen, cap):
    capacity = np.r_[0., np.cumsum(cap * chosen)]
    debt = np.arange(len(capacity)) - capacity
    left = np.minimum.accumulate(debt)
    right = np.maximum.accumulate(debt[::-1])[::-1]
    return np.diff(capacity + (left + right) / 2)


def linear_units(n):
    return math.sqrt(n) * math.log(n) / (8 * math.pi)


def intervals(p, w, unit):
    prefix = np.r_[0., np.cumsum(w - 1)]
    i, j = int(prefix.argmin()), int(prefix.argmax())
    lo, hi = sorted((i, j))
    return (prefix[j] - prefix[i]) / unit, (lo, hi, 1 if i <= j else -1)


def progressions(n, p, w, unit, qmax=None):
    """All (including non-reduced) residues, with exact omission by cardinality."""
    qmax = qmax or math.floor(math.sqrt(n) * math.log(n))
    delta = w - 1
    peak = 0.
    arg = (1, 0, 1)
    weight_bound = float(np.abs(delta).max())
    for q in range(1, qmax + 1):
        if ((n - 1) // q + 1) * weight_bound <= peak:
            break
        dev = np.bincount(p % q, weights=delta, minlength=q)
        a = int(np.abs(dev).argmax())
        if abs(dev[a]) > peak:
            peak = abs(float(dev[a]))
            arg = (q, a, 1 if dev[a] >= 0 else -1)
    return peak / unit, arg


def progression_intervals(n, p, w, goal=None):
    """Strong linear check on every residue restricted to every contained interval."""
    delta = w-1
    largest = float(np.max(np.abs(delta)))
    peak = 0.
    arg = (1,0,0,n,1)
    violations = []
    unit = linear_units(n)
    for q in range(1,math.floor(math.sqrt(n)*math.log(n))+1):
        cutoff = peak if goal is None else min(peak,goal*unit)
        if largest*((n-1)//q+1) <= cutoff:
            break
        residues = p % q
        if largest*np.bincount(residues).max() <= cutoff:
            continue
        order = np.argsort(residues,kind="stable")
        cuts = np.r_[0,np.flatnonzero(np.diff(residues[order]))+1]
        prefix = np.r_[0.,np.cumsum(delta[order])]
        lo = np.minimum(prefix[cuts],np.minimum.reduceat(prefix[1:],cuts))
        hi = np.maximum(prefix[cuts],np.maximum.reduceat(prefix[1:],cuts))
        spans = hi-lo
        top = int(np.argmax(spans))
        keep = {top} if spans[top] > peak else set()
        if goal is not None:
            keep.update(np.flatnonzero(spans > goal*unit+1e-8).tolist())
        for c in sorted(keep):
            begin = cuts[c]
            end = cuts[c+1] if c+1 < len(cuts) else len(p)
            part = prefix[begin:end+1]
            i, j = int(part.argmin()), int(part.argmax())
            l, r = sorted((i,j))
            row = (q,int(residues[order[begin]]),int(p[order[begin+l]]),
                   int(p[order[begin+r-1]]),1 if j >= i else -1)
            if spans[c] > peak:
                peak, arg = float(spans[c]), row
            if goal is not None and spans[c] > goal*unit+1e-8:
                violations.append(row)
    return peak/unit, arg, violations


def sliced_fit(n,p,chosen,cap,h0,goal=.992):
    """L1 projection onto separated progression intervals and variance tangents."""
    lack = np.r_[0.,np.cumsum(1.-cap*chosen)]
    if np.max(lack-np.minimum.accumulate(lack)) > goal*linear_units(n):
        return None
    w = balanced_weights(chosen,cap)
    start = w[chosen]
    ns = len(start)
    ident = sparse.eye(ns,format="csr")
    box = sparse.vstack([sparse.hstack([ident,-ident]),sparse.hstack([-ident,-ident])])
    rows, rhs, seen = [], [], set()
    unit = linear_units(n)
    for _ in range(35):
        linear, _, cuts = progression_intervals(n,p,w,goal)
        r = prefix_error(n,p,w)
        v = variance(r)
        h = int(np.argmax(v[h0-1:]))+h0
        if max(linear,v[h-1]) <= goal+1e-7:
            return w
        for cut in cuts:
            if cut in seen:
                continue
            q,a,left,right,sign = cut
            mask = (p%q == a) & (left <= p) & (p <= right)
            rows.append(sign*mask[chosen])
            rhs.append(unit*goal+sign*int(mask.sum()))
            seen.add(cut)
        value, grad = variance_tangent(n,p,r,h)
        rows.append(grad[chosen])
        rhs.append(goal-value+float(grad@w))
        constraints = sparse.hstack([sparse.csr_matrix(np.asarray(rows)),
                                     sparse.csr_matrix((len(rows),ns))])
        result = linprog(np.r_[np.zeros(ns),np.ones(ns)],
                         A_ub=sparse.vstack([box,constraints],format="csr"),
                         b_ub=np.r_[start,-start,rhs],
                         bounds=[(0,cap)]*ns+[(0,None)]*ns, method="highs")
        if not result.success:
            break
        w = np.zeros(len(p))
        w[chosen] = np.clip(result.x[:ns],0,cap)
    return None


def prefix_error(n, p, w):
    mass = np.zeros(n + 1)
    mass[p] = w * np.log(p.astype(float))
    return mass.cumsum() - np.arange(n + 1)


def variance(r):
    """All contained integer windows, including y=0 and h=N, via autocorrelation."""
    n = len(r) - 1
    # Subtracting a constant preserves increments and improves conditioning.
    z = r - np.mean(r)
    size = next_fast_len(2 * n + 1, real=True)
    zf = rfft(z, size)
    corr = irfft(zf.real ** 2 + zf.imag ** 2, size)[:n + 1]
    sq = np.r_[0., np.cumsum(z * z)]
    h = np.arange(1, n + 1)
    sums = sq[n+1] - sq[h] + sq[n+1-h] - 2 * corr[h]
    return np.maximum(sums, 0.) / (h * n * math.log(n) ** 2)


def variance_tangent(n, p, r, h):
    dh = r[h:] - r[:-h]
    total = np.r_[0., np.cumsum(dh)]
    lo, hi = np.maximum(0, p-h), np.minimum(p, n-h+1)
    denominator = h * n * math.log(n) ** 2
    grad = 2 * np.log(p.astype(float)) * (total[hi] - total[lo]) / denominator
    return float(dh @ dh / denominator), grad


@lru_cache(maxsize=None)
def arith(q):
    phi, mu, rem = q, 1, q
    for d in range(2, math.isqrt(q) + 1):
        if rem % d:
            continue
        phi -= phi // d
        rem //= d
        mu *= -1
        if rem % d == 0:
            mu = 0
        while rem % d == 0:
            rem //= d
    if rem > 1:
        phi -= phi // rem
        mu *= -1
    return mu / phi


def fourier(n, p, w, oversample=32, minimum_floor=.01):
    """Continuum enclosure, including all reduced a/q and all real beta.

    Both classical main terms are checked: integral from 0 to N and sum 1..N.
    A centered polynomial on a grid cell differs from its linear interpolant by
    <= pi^2 (M+N|mu/phi|)/(8 oversample^2), also valid for the integral.
    The denominator is bounded from below over the entire cell.
    """
    size = oversample * n
    weighted = w * np.log(p.astype(float))
    mass = float(weighted.sum())
    tape = np.zeros(size)
    tape[p] = weighted
    spec = rfft(tape).conj()
    spec *= np.exp((-1j * np.pi / oversample) * (np.arange(len(spec)) % (2 * oversample)))
    unit = math.sqrt(n) * math.log(n) ** 2
    low, high = 0., 0.
    witness = None
    bin_size = 64
    indices = np.arange(0, len(spec), bin_size)
    interpolation = math.pi**2/(8*oversample**2)
    envelope = np.maximum.reduceat(np.abs(spec), indices) + mass*interpolation + 1e-8
    # Each bin owns its right-hand grid cell as well.
    envelope[:-1] = np.maximum(envelope[:-1], np.abs(spec[indices[1:]]) + mass*interpolation + 1e-8)

    def scan(q, centers, reach, coeff, total):
        for a in centers:
            if math.gcd(a, q) != 1:
                continue
            center = a / q
            start = math.floor(size * center - oversample * reach)
            end = max(start+1, math.ceil(size * center + oversample * reach))
            for left in range(start, end, 32768):
                scan_chunk(q, a, center, left, min(left+32768, end), coeff, total)

    def scan_chunk(q, a, center, left, right, coeff, total):
        nonlocal low, high, witness
        grid = np.arange(left, right+1, dtype=np.int64)
        pos = grid % size
        half = np.minimum(pos, size-pos)
        val = np.where(pos <= size//2, spec[half], spec[half].conj())
        beta = (grid - center * size) / size
        arc = n * np.sinc(n * beta)
        phase = np.exp(-1j * np.pi * ((n*a) % (2*q)) / q)
        b0 = beta - np.rint(beta)
        arc_d = n * np.sinc(n*b0) / np.sinc(b0) * np.exp(1j*np.pi*b0)
        near = np.minimum(np.abs(beta[:-1]), np.abs(beta[1:]))
        near[beta[:-1] * beta[1:] <= 0] = 0
        for kind, main in (("integral", arc), ("sum", arc_d)):
            error = np.abs(val - coeff * phase * main)
            scaled = error / (unit * np.sqrt(q * (1 + n * np.abs(beta))))
            i = int(scaled.argmax())
            if scaled[i] > low:
                low = float(scaled[i])
                witness = (a, q, float(beta[i]), kind)
            upper = np.maximum(error[:-1], error[1:]) + interpolation * total
            high = max(high, float(np.max(upper / (unit * np.sqrt(q * (1+n*near))))))
    # Cheap lower bound. Then exclude the whole complement at this measured level.
    for q in range(1, 13):
        c = arith(q)
        scan(q, range(q//2+1), 8., c, mass+n*abs(c))
    floor = max(minimum_floor, low)
    high = max(floor, high)
    # phi(q) >= sqrt(q/2) gives the triangle bound above qmax at every beta.
    denom = floor*unit
    root = (mass + math.sqrt(mass*mass + 4*denom*math.sqrt(2)*n))/(2*denom)
    qmax = math.ceil(root*root)+1
    for level in range(qmax.bit_length()):
        first = 2**level
        limit = min(2*first-1, qmax)
        cutoff = max(floor, low) * unit * math.sqrt(first) - n*min(1., math.sqrt(2/first))
        if cutoff > mass+1e-8:
            break
        flags = np.r_[False, envelope >= cutoff-1e-8, False].astype(np.int8)
        runs = np.flatnonzero(np.diff(flags)).reshape(-1, 2)
        for q in range(first, limit+1):
            coeff = arith(q)
            total = mass+n*abs(coeff)
            reach = (total/(max(floor, low)*unit))**2/q-1
            if reach < 0:
                continue
            if len(runs) > 16 or cutoff <= 0:
                centers = range(q//2+1)
            else:
                possible = set()
                for b, e in runs:
                    lo = max(0, math.ceil(q*(b*bin_size/size-reach/n)-1e-10))
                    hi = min(q//2, math.floor(q*(e*bin_size/size+reach/n)+1e-10))
                    possible.update(range(lo, hi+1))
                centers = sorted(possible)
            scan(q, centers, reach, coeff, total)
    return low, high + 1e-8, witness


def cut_weights(n, p, chosen, w, cap, h0, goal=.965):
    """Kelley outer approximation of the variance epigraph on one support.

    The LP also separates every interval and progression. A box around the
    starting weights is widened only if necessary. The final Fourier check is
    independent of this fit.
    """
    unit = linear_units(n)
    ix = np.flatnonzero(chosen)
    start = w[ix].copy()
    rows, rhs = [], []
    best = None
    seen = set()
    for iteration in range(48):
        r = prefix_error(n, p, w)
        v = variance(r)
        h = int(np.argmax(v[h0-1:])) + h0
        ap, (q, a, sign_a) = progressions(n, p, w, unit)
        interval, (lo, hi, sign_i) = intervals(p, w, unit)
        value = max(ap, interval, v[h-1])
        if best is None or value < best[0]:
            best = (value, w.copy())
        # Include the quadratic supporting plane even when the initial point works.
        qv, g = variance_tangent(n, p, r, h)
        proposals = [(("v", iteration), qv, g[ix])]
        if ap > goal:
            proposals.append((("a", q, a, sign_a), ap, sign_a * (p[ix] % q == a) / unit))
        if interval > goal:
            proposals.append((("i", lo, hi, sign_i), interval,
                              sign_i * ((lo <= ix) & (ix < hi)) / unit))
        for key, actual, grad in proposals:
            if key not in seen:
                rows.append(np.r_[grad, -1.])
                rhs.append(float(grad @ w[ix] - actual))
                seen.add(key)
        if value <= goal and iteration:
            break
        radius = min(cap, .25 + .22 * iteration)
        bounds = list(zip(np.maximum(0., start-radius), np.minimum(cap, start+radius)))
        # Maximizing proximity to the start in tie cases is supplied by the box.
        result = linprog(np.r_[np.zeros(len(ix)), 1.], A_ub=np.asarray(rows), b_ub=rhs,
                         bounds=bounds+[(0., None)], method="highs")
        if not result.success:
            raise RuntimeError(result.message)
        w = np.zeros(len(p))
        w[ix] = np.clip(result.x[:-1], 0., cap)
    return best[1]


def edge_count(n, p, k):
    """Integer count of ordered pairs in the WHOLE window, loops included."""
    left = np.searchsorted(p, n-2*k+2-p, side="left")
    right = np.searchsorted(p, n-p, side="right")
    return int(np.sum(right-left))


def hmin(v):
    bad = np.flatnonzero(v > 1.)
    return int(bad[-1] + 2) if len(bad) else 1


def lower_bound(n, k, h0):
    """Use one forced empty window per reflected pair, allowing long-scale differences."""
    best = 0.
    for s in range(1, min(k, (n+1)//2)+1):
        if s >= h0:
            best = max(best, ((n-2*s+2)//2) * s / (n*math.log(n)**2))
        elif h0 + s <= n:
            pairs = max(0, min((n-2*s+1)//2, n-h0-2*s+1))
            best = max(best, pairs * s*s / (2*n*math.log(n)**2 *
                                            (math.sqrt(h0+s)+math.sqrt(h0))**2))
    return best


def pick(n, p, k, cap, targets):
    """Rank constructors cheaply, then separate cuts on the selected supports."""
    unit = linear_units(n)
    ranked = {h: [] for h in targets}
    for cycle in (False, True):
        for seed in range(24):
            chosen = support(n, p, k, seed, cycle=cycle)
            w = balanced_weights(chosen, cap)
            v = variance(prefix_error(n, p, w))
            line = max(progressions(n, p, w, unit, 32)[0], intervals(p, w, unit)[0])
            for h in targets:
                ranked[h].append((max(line, float(v[h-1:].max())), seed, cycle))
    fits = []
    for h in targets:
        choices = sorted(ranked[h])
        best = None
        for _, seed, cycle in choices[:3]:
            chosen = support(n, p, k, seed, cycle=cycle)
            w = cut_weights(n, p, chosen, balanced_weights(chosen, cap), cap, h)
            v = variance(prefix_error(n, p, w))
            line = max(progressions(n, p, w, unit)[0], intervals(p, w, unit)[0])
            score = max(line, float(v[h-1:].max()))
            if best is None or score < best[0]:
                best = (score, seed, cycle, w)
            if score <= .985:
                break
        refine = (cap == 3 or n == 4096) and linear_floor(n,k,cap) <= 1
        if refine and max(best[0],progression_intervals(n,p,best[3])[0]) > 1:
            for _, seed, cycle in choices:
                S = support(n,p,k,seed,cycle=cycle)
                w = sliced_fit(n,p,S,cap,h)
                if w is not None:
                    best = (0.,seed,cycle,w)
                    break
        fits.append((h, *best[1:]))
    return fits


def grid(n):
    ell = math.log(n)
    ks = sorted({math.floor(ell**a) for a in (1.25, 1.5, 1.75, 2.)} |
                {round(v*ell**2) for v in (.47, .64, .82, 1.3, 1.7, 2.4)})
    for k in ks:
        yield k, 4., ([1] if k < .82*ell**2 else [1, math.ceil(8*ell**2)])
    yield math.floor(ell**1.5), 3., [1]


def metrics(n, p, w, minimum_floor=.01):
    unit = linear_units(n)
    iv, ia = intervals(p, w, unit)
    ap, aa = progressions(n, p, w, unit)
    fv, fu, fa = fourier(n, p, w, minimum_floor=minimum_floor)
    sliced, sa, _ = progression_intervals(n,p,w)
    count_main = np.sum(1 / np.log(np.arange(2, n+1, dtype=float)))
    # integral_2^N dt/log(t) <= sum_{m=2}^N 1/log(m) by monotonicity.
    count_cap = max(np.abs(w-1).sum(), w.sum()+count_main) / (math.sqrt(n)*math.log(n)**2)
    return ((float(ap), float(iv), fv, fu),
            {"AP": list(aa), "I_indices": list(ia), "F": list(fa), "count_F_ub":float(count_cap),
             "sliced":float(sliced), "sliced_arg":list(sa)},
            variance(prefix_error(n, p, w)))


def surface_rows(n, k, cap, hfit, filename, data, arg, v):
    ap, iv, f_lo, f_hi = data
    D = {"N0": n, "k": k, "B": cap, "fit_H0": hfit, "grade": "n",
         "world": str(filename)}
    ilow = linear_floor(n,k,cap)
    for fam, low, high in (("AP", 0., ap), ("I", ilow, iv), ("F", 0., f_hi)):
        attr = ({"witness_residual": [f_lo, f_hi], "arg": arg["F"]} if fam == "F"
                else {"witness_residual": high, "arg": arg["AP" if fam == "AP" else "I_indices"]})
        row = dict(D, family=fam, tau_star=[low, high], **attr)
        if low > 1:
            row.update(dead=True, certificate=linear_exclusion(n,primes(n),k,cap))
        yield row
    yield dict(D, family="F_count", tau_star=[0.,arg["count_F_ub"]],
               witness_residual=arg["count_F_ub"], bound="mass_triangle")
    yield dict(D, family="APxI", tau_star=[ilow,arg["sliced"]],
               witness_residual=arg["sliced"], arg=arg["sliced_arg"])
    nh = hmin(v)
    for h in sorted({1, hfit, min(n, nh), *(min(n, h) for h in (128, 512, 2048, n//2, n))}):
        ih = int(np.argmax(v[h-1:]))+h
        val = float(v[ih-1])
        floor = lower_bound(n, k, h)
        for fam, low, upper in (("V", floor, val),
                                ("AP+I+V+F", max(ilow,floor), max(val,ap,iv,f_hi,arg["count_F_ub"]))):
            row = dict(D, family=fam, H0=h, tau_star=[low, upper],
                       witness_residual=upper, max_variance_h=ih, variance_Hmin=nh)
            if low > 1:
                row.update(dead=True, certificate=(variance_exclusion(n,k,h) if floor > 1
                                                    else linear_exclusion(n,primes(n),k,cap)))
            yield row


def encode(row):
    return json.dumps(row, ensure_ascii=False, allow_nan=False, separators=(",", ":"))


def linear_exclusion(n, p, k, cap, tau=1.):
    """Positive p empties its whole reflected interval. An interval sums cap on survivors."""
    unit = tau*linear_units(n)
    lo = np.searchsorted(p, n-2*k+2-p)
    hi = np.searchsorted(p, n-p, side="right")
    surv = (hi-lo <= unit) & ~((n-2*k+2 <= 2*p) & (2*p <= n))
    prefix = np.r_[0., np.cumsum(1.-cap*surv)]
    gaps = prefix-np.minimum.accumulate(prefix)
    end = int(np.argmax(gaps))
    if gaps[end] <= unit:
        return None
    begin = int(prefix[:end+1].argmin())
    return {"rule":"I_reflection_cap", "p_first":int(p[begin]), "p_last":int(p[end-1]),
            "true":end-begin, "survivors":int(surv[begin:end].sum()), "cap":cap,
            "deficit":float(gaps[end]), "tolerance_count":unit, "interval_multiplier":1}


@lru_cache(maxsize=None)
def linear_floor(n, k, cap):
    p = primes(n)
    lo, hi = 0., len(p)/linear_units(n) + 1
    for _ in range(34):
        mid = (lo+hi)/2
        if linear_exclusion(n,p,k,cap,mid):
            lo = mid
        else:
            hi = mid
    return lo


def variance_exclusion(n, k, h0):
    # Locate a single row of the lifted empty-interval lower bound with value > 1.
    if lower_bound(n, k, h0) <= 1:
        return None
    left, right = 0, k
    while right-left > 1:
        s = (left+right)//2
        if lower_bound(n, s, h0) > 1:
            right = s
        else:
            left = s
    return {"rule":"V_empty_pairs", "s":right, "ratio":lower_bound(n,right,h0),
            "h_used":([right] if right >= h0 else [h0,h0+right])}


def prices(rows):
    profiles = []
    for n in SIZES:
        p = primes(n)
        cap = 4.
        l, r = 0, n//2
        while r-l > 1:
            k = (l+r)//2
            if linear_exclusion(n,p,k,cap):
                r = k
            else:
                l = k
        linear_dead = r
        byfile = {}
        for row in rows:
            if row["N0"] == n and row["B"] <= cap:
                byfile.setdefault(row["world"], {})[row["family"]] = row
        cases = []
        for h in sorted({1,128,512,2048,n//2,n}):
            floor, ceiling, sources = {}, {}, {}
            for keys, label in ((("AP","I","F","F_count"),"linear_F"), ((),"V"),
                                (("AP","I","F","F_count"),"all"),
                                (("APxI","F","F_count"),"all_sliced")):
                eligible = [name for name, pack in byfile.items()
                            if all(pack[key]["tau_star"][1] <= 1 for key in keys)
                            and (label == "linear_F" or pack["V"]["variance_Hmin"] <= h)]
                target = max(eligible, key=lambda a:byfile[a]["I"]["k"], default=None)
                floor[label] = byfile[target]["I"]["k"] if target else 0
                sources[label] = target
            l, r = 0, n//2+1
            while r-l > 1:
                k = (l+r)//2
                if lower_bound(n,k,h) > 1:
                    r = k
                else:
                    l = k
            vdead = r if r <= n//2 else None
            ceiling.update(linear_F=linear_dead-1, V=(vdead-1 if vdead else n//2),
                           all=min(linear_dead, vdead or n//2+1)-1)
            ceiling["all_sliced"] = ceiling["all"]
            cases.append({"H0":h, "lower":floor, "upper":ceiling, "worlds":sources,
                          "variance_first_excluded":vdead, "variance_certificate":
                              variance_exclusion(n,vdead,h) if vdead else None})
        real_data, _, real_v = metrics(n,p,np.ones(len(p)),minimum_floor=.08)
        profiles.append({"grade":"n", "N0":n, "B":cap,
                         "real_units":{"AP":0., "I":0., "V":float(real_v.max()),
                                       "F":[real_data[2],real_data[3]]},
                         "linear_first_excluded":linear_dead,
                         "linear_certificate":linear_exclusion(n,p,linear_dead,cap), "cases":cases})
    return profiles


def save_surface(rows):
    product("surface.jsonl").write_text("".join(encode(row)+"\n" for row in rows))
    product("price.json").write_text(json.dumps(prices(rows), indent=2, allow_nan=False)+"\n")


def save_world(n,p,k,cap,hfit,seed,cycle,w):
    positive = w > 0
    assert edge_count(n,p[positive],k) == 0 and w.min() >= 0 and w.max() <= cap
    filename = product("worlds", f"n{n}-k{k}-b{cap:g}-h{hfit}.npz")
    data,arg,v = metrics(n,p,w)
    np.savez_compressed(filename,N0=n,k=k,B=cap,fit_H0=hfit,seed=seed,cycle=cycle,
                        p=p[positive],f=w[positive],J_units=v)
    print(n,k,cap,hfit,*(round(x,3) for x in data),round(float(v.max()),3),hmin(v),flush=True)
    return list(surface_rows(n,k,cap,hfit,filename,data,arg,v))


def build():
    rows = []
    for n in SIZES:
        p = primes(n)
        for k, cap, targets in grid(n):
            for hfit, seed, cycle, w in pick(n, p, k, cap, targets):
                rows.extend(save_world(n,p,k,cap,hfit,seed,cycle,w))
    save_surface(rows)


def verify_templates():
    for n in (1024, 1026):
        odd = np.arange(1,n,2)
        for k in (1,2,7,16):
            for r in (1,3):
                d = 2*r+2
                groups = np.arange(n//(3*k*d*(d//2))+4)
                anchors = (groups**2 + 3*groups) % d
                total = np.zeros(len(odd))
                for shift in range(d):
                    f = smooth_world(n,odd,k,r,(anchors+shift)%d)
                    assert f.min() >= 0 and f.max() <= d/r+1e-12
                    assert edge_count(n,odd[f>0],k) == 0
                    total += f
                keep = 2*np.abs(odd-(n-k+1)//2) > k
                assert np.allclose(total,d*keep,atol=2e-12)
    ones = lambda p: np.ones(len(p))
    assert streamed_test(64,ones,1,4.,4.)
    assert not streamed_test(64,ones,1,1e-4,4.)
    assert not streamed_test(64,lambda p: np.zeros(len(p)),1,4.,4.)
    assert first_smooth(64,8,3.,lambda value: edge_count(64,primes(64)[value(primes(64))>0],8)==0)


def same_numbers(a, b):
    if isinstance(a, dict):
        return a.keys() == b.keys() and all(same_numbers(a[k],b[k]) for k in a)
    if isinstance(a, list):
        return len(a) == len(b) and all(same_numbers(x,y) for x,y in zip(a,b))
    if isinstance(a, float):
        return math.isclose(a,b,abs_tol=2e-9,rel_tol=2e-9)
    return a == b


def stored_arg_value(row, n, p, w):
    if row["family"] == "APxI":
        q,a,l,r,sign = row["arg"]
        mask = (p%q == a) & (l <= p) & (p <= r)
        return sign*np.sum((w-1)[mask])/linear_units(n)
    if row["family"] == "AP":
        q, a, sign = row["arg"]
        assert 1 <= q <= math.sqrt(n)*math.log(n) and 0 <= a < q
        return sign*np.sum((w-1)[p % q == a])/linear_units(n)
    if row["family"] == "I":
        i, j, sign = row["arg"]
        assert 0 <= i <= j <= len(p)
        return sign*np.sum(w[i:j]-1)/linear_units(n)
    a, q, beta, kind = row["arg"]
    assert math.gcd(a,q) == 1 and q >= 1 and kind in ("integral","sum")
    main = (n*np.sinc(n*beta)*np.exp(1j*np.pi*n*beta) if kind == "integral"
            else np.exp(2j*np.pi*beta*np.arange(1,n+1)).sum())
    actual = abs(np.dot(w*np.log(p.astype(float)),np.exp(2j*np.pi*(a/q+beta)*p.astype(float)))
                 - arith(q)*main)
    return actual / (math.sqrt(q*n*(1+abs(beta)*n))*math.log(n)**2)


def verify(measure=False):
    verify_templates()
    rows = [json.loads(s) for s in product("surface.jsonl").read_text().splitlines()]
    groups = {}
    for row in rows:
        groups.setdefault(row["world"], []).append(row)
    expected = {(n, k, cap, hfit) for n in SIZES for k, cap, hs in grid(n) for hfit in hs}
    found = set()
    measured = []
    for name, old in groups.items():
        file = product("worlds", Path(name).name)
        if str(file) != name:
            raise ValueError(name)
        with np.load(file, allow_pickle=False) as z:
            n, k, cap, hfit = int(z["N0"]), int(z["k"]), float(z["B"]), int(z["fit_H0"])
            p, u, f = primes(n), z["p"], z["f"]
            assert np.all(u[1:] > u[:-1]) and np.all(np.isin(u, p))
            assert np.all((0 < f) & (f <= cap)) and edge_count(n, u, k) == 0
            w = np.zeros(len(p))
            w[np.searchsorted(p, u)] = f
            S = support(n, p, k, int(z["seed"]), cycle=bool(z["cycle"]))
            assert np.all(S[w > 0])
            data, arg, v = metrics(n, p, w)
            assert np.allclose(v, z["J_units"], rtol=2e-10, atol=2e-10)
            r = prefix_error(n, p, w)
            critical = {1, k, n//2, n, int(v.argmax())+1, int(v[hfit-1:].argmax())+hfit,
                        max(1,min(n,hmin(v)-1)), min(n,hmin(v))}
            critical.update(np.flatnonzero(np.abs(v-1)<1e-8)+1)
            for h in critical:
                direct = np.sum((r[h:]-r[:-h])**2)/(h*n*math.log(n)**2)
                assert abs(direct-v[h-1]) < 2e-8
            actual = stored_arg_value({"family":"F","arg":arg["F"]},n,p,w)
            assert abs(actual-data[2]) < 3e-8
        new = list(surface_rows(n, k, cap, hfit, file, data, arg, v))
        found.add((n, k, cap, hfit))
        measured.extend(new)
        if measure:
            continue
        assert len(new) == len(old)
        for x, y in zip(new, old):
            assert x.keys() == y.keys()
            for key in x:
                if key == "arg":
                    val = stored_arg_value(y,n,p,w)
                    expected_val = y["witness_residual"][0] if y["family"] == "F" else y["witness_residual"]
                    assert abs(val-expected_val) < 3e-8
                else:
                    assert same_numbers(y[key],x[key])
            assert x["tau_star"][0] <= x["tau_star"][1] + 1e-8
    assert found == expected
    if measure:
        save_surface(measured)
    else:
        assert same_numbers(json.loads(product("price.json").read_text()),prices(measured))
    print(encode({"grade":"n", "worlds":len(groups), "rows":len(measured), "edges":0}))


if __name__ == "__main__":
    parser = argparse.ArgumentParser(description=__doc__)
    parser.add_argument("command", nargs="?", choices=("build", "verify", "measure"), default="build")
    opts = parser.parse_args()
    if opts.command == "build":
        build()
    else:
        verify(measure=opts.command == "measure")
