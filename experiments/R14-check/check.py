"""Independent exact checks. Run from the repository root with tools/run-limited.sh."""

import csv
from collections import defaultdict
from fractions import Fraction as F
from functools import cache
from itertools import combinations, product
from math import gcd, isqrt, lcm, prod, sqrt
from pathlib import Path


OUT = Path(__file__).parent
TEST_PRIMES = (2, 3, 5, 7, 11, 13, 17, 19)


def divisors(primes):
    divs = {1: ()}
    for p in primes:
        divs.update({d * p: factors + (p,) for d, factors in divs.items()})
    return divs


def b2(x, d):
    """2d times the sawtooth, including at a pole."""
    residue = x % d
    return 2 * residue - d if residue else 0


def direct_counts(primes):
    """Intersect the two bit sets of positive summands. Index 0 represents N=P."""
    period = prod(primes)
    units = [a for a in range(1, period) if gcd(a, period) == 1]
    left = sum(1 << a for a in units)
    reversed_units = sum(1 << (period - a) for a in units)
    density_num = [0] * period
    residual_num = [0] * period
    for n in range(1, period + 1):
        reflected = reversed_units >> (period - n)
        count = (left & reflected).bit_count()
        theta = (left & (reflected | (reversed_units << n))).bit_count()
        assert theta == prod(p - 2 + (n % p == 0) for p in primes)
        density_num[n % period] = theta
        residual_num[n % period] = period * count - n * theta
    return residual_num, density_num


def check_one(primes, residual):
    period = prod(primes)
    predicted = [0] * period
    for u, factors in divisors(primes).items():
        if u == 1:
            continue
        for s, other in divisors(p for p in primes if p not in factors).items():
            inverse = pow(s, -1, u)
            multiplier = -((-1) ** (len(factors) + len(other))) * (period // u)
            step = u * s
            block = [multiplier * b2(i * inverse, u) if gcd(i, s) == 1 else 0
                     for i in range(step)]
            for n in range(period):
                predicted[n] += block[n % step]
    assert predicted == residual, ("(1)", primes)
    assert all(residual[-n] == -v for n, v in enumerate(residual))


def check_two(primes, residual):
    period = prod(primes)
    for g, gprimes in divisors(primes).items():
        qprimes = tuple(p for p in primes if p not in gprimes)
        reduced = period // g
        accum = [0]*reduced
        for b, bprimes in divisors(qprimes).items():
            if b == 1:
                continue
            vec = [b2(x,b) for x in range(b)]
            multipliers = [*gprimes, *(pow(p,-1,b) for p in qprimes if p not in bprimes)]
            for h in multipliers:
                vec = [a-vec[h*x % b] for x,a in enumerate(vec)]
            factor = -((-1)**(len(gprimes)+len(bprimes))) * (period//b)
            for n in range(reduced):
                accum[n] += factor*vec[n % b]
        assert all(a == residual[g*n] for n,a in enumerate(accum) if gcd(n,reduced)==1), (
            "(2)", primes, g)


def character_logs(p):
    for generator in range(2, p):
        powers = [pow(generator, i, p) for i in range(p - 1)]
        if len(set(powers)) == p - 1:
            log = [0] * p
            for j, x in enumerate(powers):
                log[x] = j
            return log
    raise ValueError(p)


@cache
def ramanujan(m):
    # c_m(j) = sum_{d | gcd(m,j)} d mu(m/d).
    mobius = [0] * (m + 1)
    mobius[1] = 1
    for d in range(2, m + 1):
        mobius[d] = -sum(mobius[e] for e in range(1, d) if d % e == 0)
    return [sum(d * mobius[m // d] for d in range(1, m + 1)
                if m % d == 0 and j % d == 0) for j in range(m)]


def trace_table(coeffs):
    m = len(coeffs)
    cm = ramanujan(m)
    return [sum(a * cm[(i + j) % m] for i, a in enumerate(coeffs))
            for j in range(m)]


def character_data(primes, ks):
    """Evaluate the actual primitive characters, collecting Galois conjugates exactly."""
    odd = primes[1:]
    q = prod(odd)
    den = q * prod(p - 2 for p in odd)
    exp_num = [0] * q  # den times the sum in (3), before multiplying by A_0
    energy = {}
    num_odd = 0
    for f, factors in divisors(odd).items():
        if f == 1:
            continue
        orders = tuple(p - 1 for p in factors)
        logs = [character_logs(p) for p in factors]
        units = [x for x in range(1, f) if gcd(x, f) == 1]
        unit_logs = [tuple(log[x % p] for p, log in zip(factors, logs)) for x in units]
        omitted = [p for p in primes if p not in factors]
        df = f * prod(p - 2 for p in factors)
        seen = set()
        values = [0] * f
        e_num = dict.fromkeys(ks, 0)
        for powers in product(*(range(1, order) for order in orders)):
            if powers in seen:
                continue
            m = lcm(*(order // gcd(order, j) for j, order in zip(powers, orders)))
            orbit = {tuple(t * j % order for j, order in zip(powers, orders))
                     for t in range(m) if gcd(t, m) == 1}
            seen.update(orbit)
            multipliers = [m * j // order for j, order in zip(powers, orders)]
            unit_phases = [sum(a * b for a, b in zip(multipliers, row)) % m
                           for row in unit_logs]

            def phase(x):
                return sum(a * log[x % p] for a, log, p in
                           zip(multipliers, logs, factors)) % m

            coeffs = [0] * m
            for x, j in zip(units, unit_phases):
                coeffs[-j % m] += b2(x, f)
            if sum(powers) % 2 == 0:
                assert not any(coeffs), ("even S", f, powers)
                continue
            num_odd += len(orbit)
            coeffs = [-((-1) ** len(factors)) * a for a in coeffs]
            for p in omitted:
                j = phase(p)
                coeffs = [a - coeffs[(i + j) % m] for i, a in enumerate(coeffs)]
            # coeffs evaluated at zeta_m now give df * b_chi.
            if not any(coeffs):
                continue
            traces = trace_table(coeffs)
            for x, j in zip(units, unit_phases):
                values[x] += traces[j]
            # Trace(b * conjugate(b) * zeta_m^j), using the same numerator.
            square_traces = [sum(a * traces[(j - i) % m] for i, a in enumerate(coeffs))
                             for j in range(m)]
            for k in ks:
                if gcd(k, f) == 1:
                    e_num[k] += square_traces[phase(k)]
        assert len(seen) == prod(p - 2 for p in factors)
        for n in range(q):
            exp_num[n] += values[n % f] * (den // df)
        energy[f] = {k: F(v, df * df) for k, v in e_num.items()}
    assert num_odd == prod(p - 1 for p in odd) // 2
    return den, exp_num, energy, num_odd


@cache
def root_parts(n):
    # sqrt(n) = outer * sqrt(squarefree).
    outer, remaining = 1, n
    for d in range(2, isqrt(n) + 1):
        while remaining % (d * d) == 0:
            outer *= d
            remaining //= d * d
    return outer, remaining


def rational(x):
    return {1: F(x)} if x else {}


def root(x):
    x = F(x)
    if not x:
        return {}
    outer, d = root_parts(x.numerator * x.denominator)
    return {d: F(outer, x.denominator)}


def scale(terms, x):
    return {d: a * x for d, a in terms.items() if a * x}


def plus(a, b):
    c = a.copy()
    for d, x in b.items():
        c[d] = c.get(d, 0) + x
    return {d: x for d, x in c.items() if x}


def times(a, b):
    c = defaultdict(F)
    for d, x in a.items():
        for e, y in b.items():
            common = gcd(d, e)
            c[(d // common) * (e // common)] += x * y * common
    return {d: v for d, v in c.items() if v}


def formatted(terms):
    return "+".join(str(a) if d == 1 else f"{a}*sqrt({d})"
                    for d, a in sorted(terms.items())).replace("+-", "-") or "0"


def approx(terms):
    return sum(float(a) * sqrt(d) for d, a in terms.items())


def moments_direct(residual, theta, k, sample):
    period = len(theta)
    groups = defaultdict(lambda: [0] * 5)
    for n in sample:
        right = k * n % period
        l, r = residual[n], residual[right]
        g = groups[theta[n], theta[right]]
        g[0] += l * l
        g[1] += l * r
        g[2] += r * r
        g[3] += l
        g[4] += r
    assert all(sl == sr == 0 for _, _, _, sl, sr in groups.values())
    size = len(sample)
    plain = tuple(F(sum(s[i] for s in groups.values()), period ** 2 * size)
                  for i in range(3))
    v, w, c = F(0), F(0), {}
    for (a, b), (ll, lr, rr, _, _) in groups.items():
        v += F(ll, a)
        w += F(rr, b)
        c = plus(c, scale(root(F(1, a * b)), lr))
    factor = F(1, size * period)
    return {1: (plain[0], rational(plain[1]), plain[2]),
            F(1, 2): (v * factor, scale(c, factor), w * factor)}


def locals_for(odd, gamma):
    a = {p: F(p - 2, p - 1) for p in odd}
    l2 = {p: x * x if gamma == 1 else x for p, x in a.items()}
    v = {p: F(p - 1, p) * l2[p] for p in odd}
    t = {p: v[p] + F(1, p) for p in odd}
    u = {p: scale(plus(rational(1), scale(root(l2[p]), p - 1)), F(1, p))
         for p in odd}
    return l2, v, t, u


@cache
def dedekind(z, d):
    if d == 1:
        return F(0)
    a = z % d
    assert gcd(a, d) == 1
    return F(a*a + d*d + 1, 12*a*d) - F(1, 4) - dedekind(d % a, a)


@cache
def unit_dedekind(z, factors):
    d = prod(factors)
    # Definition by a fresh sum over units, checked against ordinary reciprocity and Mobius.
    by_units = F(sum(b2(x, d) * b2(z*x, d) for x in range(1, d) if gcd(x, d) == 1),
                 4 * d * d)
    by_divisors = sum((-1) ** (len(factors) - len(fs)) * dedekind(z % b, b)
                      for b, fs in divisors(factors).items())
    assert by_units == by_divisors
    return by_units


def moment_fourteen(primes, k, right_variance):
    odd = primes[1:]
    eligible = tuple(p for p in odd if k % p)
    omitted = tuple(p for p in odd if k % p == 0)
    _, _, t, u = locals_for(odd, 1)
    beta = {p: F(1, p*(p-1)) for p in odd}
    tau_omitted = prod(u[p][1] for p in omitted) if not right_variance else 1
    value = F(0)
    for d, fs in divisors(eligible).items():
        if d == 1:
            continue
        z = 1 if right_variance else k % d
        shifts = {z: 1}
        for p in primes:
            if p in fs:
                continue
            inverse = pow(p, -1, d)
            new = defaultdict(int)
            for j, c in shifts.items():
                new[j] += 2*c
                new[j*p % d] -= c
                new[j*inverse % d] -= c
            shifts = {j: c for j, c in new.items() if c}
        operated = sum(c * unit_dedekind(j, fs) for j, c in shifts.items())
        weight = prod((p-1)*beta[p] for p in fs)
        weight *= prod(t[p]-beta[p] for p in eligible if p not in fs)
        value += 4 * weight * tau_omitted * operated
    return value


def model_one(p, gamma):
    if p == 2:
        return rational(F(-1, 4))
    _, v, t, u = locals_for((p,), gamma)
    proposal_in = p * v[p] / (p-2)
    kp = F(2*p, p+1)
    proposal_out = t[p] * kp
    phase = times(u[p], root(kp/(proposal_in + proposal_out)))
    return scale(phase, F(1-p, 2*p))


def model_value(k, gamma):
    for p in TEST_PRIMES:
        for j in (1, 2, 3):
            if k == p ** j:
                return scale(model_one(p, gamma), F(1, p**(j-1)))
    for p, q in combinations(TEST_PRIMES, 2):
        if k == p*q:
            return times(model_one(p, gamma), model_one(q, gamma))
    return None


def exact_pearson(c, norm_sq):
    if not norm_sq:
        return ""
    a, b = isqrt(norm_sq.numerator), isqrt(norm_sq.denominator)
    if a*a == norm_sq.numerator and b*b == norm_sq.denominator:
        return formatted(scale(c, F(b, a)))
    return f"({formatted(c)})/sqrt({norm_sq})" if c else "0"


def run(w, writer, layer_writer):
    primes = tuple(p for p in TEST_PRIMES if p <= w)
    odd = primes[1:]
    period = prod(primes)
    q = period // 2
    ks = sorted({1, q, *TEST_PRIMES, *(p*p for p in TEST_PRIMES),
                 *(p**3 for p in odd), *(p*r for p, r in combinations(TEST_PRIMES, 2))})
    residual, theta = direct_counts(primes)
    check_one(primes, residual)
    check_two(primes, residual)
    den, predicted, energy, num_odd = character_data(primes, ks)
    phi = prod(p-1 for p in primes)
    for n in range(0, period, 2):
        # A_0 = theta / phi(P). D = residual / P.
        assert residual[n] * phi * den == period * theta[n] * predicted[n % q], ("(3)", w, n)
    delta = F(phi, period)
    moment14_cache = {}
    layer_count = 0
    for k in ks:
        even = range(0, period, 2)
        direct = moments_direct(residual, theta, k, even)
        p_layer = next((p for p in odd if k in (p, p*p, p**3)), None)
        layers = {}
        if p_layer:
            for zero in (True, False):
                sample = [n for n in even if (n % p_layer == 0) == zero]
                layers[zero] = moments_direct(residual, theta, k, sample)
        for gamma in (1, F(1, 2)):
            l2, v, t, u = locals_for(odd, gamma)
            weight = {f: prod(v[p] if f % p == 0 else t[p] for p in odd)
                      * (1 if gamma == 1 else 1/delta) for f in energy}
            V = sum(weight[f] * en[1] for f, en in energy.items())
            VM = sum(weight[f] * en[k] for f, en in energy.items())
            VI = sum(weight[f] * en[1] for f, en in energy.items() if gcd(k, f) == 1)
            c, W = rational(VM), VI
            for p in odd:
                if k % p == 0:
                    c = times(c, scale(u[p], 1/t[p]))
                    W /= t[p]
            assert (V, c, W) == direct[gamma], ("(4)(5)", w, k, gamma)
            if gamma == 1:
                assert c.get(1, 0) == moment_fourteen(primes, k, False), ("(14) C", w, k)
                common = gcd(q, k)
                if common not in moment14_cache:
                    moment14_cache[common] = moment_fourteen(primes, common, True)
                assert W == moment14_cache[common], ("(14) W", w, k)
                if w == 7 and k == 5:
                    assert (V, c[1], W) == (F(9808,11025), F(256,2205), F(128,441))
            rho = approx(c) / sqrt(float(V*W)) if V*W else None
            model_exact = model_value(k, gamma)
            model = None if model_exact is None else approx(model_exact)
            rounded = lambda a: "" if a is None else f"{a:.10f}"
            diff = rho - model if rho is not None and model is not None else None
            rho_text = exact_pearson(c, V*W)
            model_text = "" if model_exact is None else formatted(model_exact)
            diff_text = f"({rho_text})-({model_text})" if diff is not None else ""
            writer.writerow((w, gamma, k, V, formatted(c), W, VM/V, VI/V,
                             rounded(rho), rounded(model), rounded(diff),
                             rho_text, model_text, diff_text))
            if p_layer:
                p = p_layer
                for zero in (True, False):
                    target_v = VI/t[p] if zero else VI*l2[p]/t[p]+(V-VI)*F(p,p-1)
                    target_c = scale(rational(1) if zero else root(l2[p]), VM/t[p])
                    target_w = VI/t[p]
                    assert (target_v, target_c, target_w) == layers[zero][gamma], (
                        "(7)", w, k, gamma, zero)
                    # Square (7) only after carrying the sign in the covariance check above.
                    if target_w:
                        M, I = VM/V, VI/V
                        rho2 = (M/I)**2 if zero else M*M/(I*(I+(1-I)*t[p]/v[p]))
                        assert times(target_c, target_c) == rational(rho2 * target_v * target_w)
                    else:
                        rho2 = ""
                    layer_writer.writerow((w, gamma, k, p, int(zero), target_v,
                                           formatted(target_c), target_w, rho2))
                    layer_count += 1
    print(f"w={w} P={period} (1)(2): {period}, (3): {q}, odd characters: {num_odd}, "
          f"k: {len(ks)}, (7) layer/gamma rows: {layer_count}", flush=True)


if __name__ == "__main__":
    with (OUT / "moments.tsv").open("w") as mf, (OUT / "layers.tsv").open("w") as lf:
        mw, lw = (csv.writer(stream, delimiter="\t", lineterminator="\n") for stream in (mf, lf))
        mw.writerow(("w","gamma","k","V_exact","C_exact","W_exact","M_exact","I_exact",
                     "Pearson","phase_model","exact_minus_model",
                     "Pearson_exact","phase_model_exact","difference_exact"))
        lw.writerow(("w","gamma","k","p","p_divides_N","V_layer","C_layer","W_layer","rho_squared"))
        for depth in (5, 7, 11, 13):
            run(depth, mw, lw)
