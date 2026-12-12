#!/usr/bin/env python3
"""Memory estimate: default <32 MiB RSS, two float64 tables (<0.7 MiB), scalar quadrature.
An individual exact box uses O(r) live stack, with up to 3**r colorings per sweep.
Run with the project's tools/run-limited.sh -m 1 python3 -B and this file's absolute path.
Default: reproduce the recorded binary mixes. --at U THETA: one mix. --box: one log box.
"""
import argparse
from array import array
from fractions import Fraction
from functools import lru_cache
from itertools import combinations, product
import json
import math
from pathlib import Path
from tempfile import NamedTemporaryFile


ROOT = Path(__file__).resolve().parent
OBJECT = ROOT / "regions.json"
ETA = Fraction(7, 32)
CAP = Fraction(153, 256)
BV = 0.5
EG = math.exp(0.57721566490153286)
K = 6.78273257
US = (3.5, 3.75, 3.95, 4.)
LEVELS = (249 / 448, .565, .57, .575, .58, .585, .59, float(CAP))


def uniform_level(u):
    return max(57 / 112, 57 / 64 - 1.5 / u)


def parameters(theta):
    return 2 * theta - 1, (57 / 32 - 2 * theta) / 3


def box_class(u, theta, t):
    """Exact rational support and the complete (6.3) test for an individual box.
    End faces are reported in the limiting closed factorization geometry.
    """
    sigma = sum(t)
    prefix = 0
    triple = 0
    if any(v <= 0 for v in t) or any(x <= y for x, y in zip(t, t[1:])):
        raise ValueError("use strictly descending positive exponents")
    if t and (t[0] > 1 / u or 2 * t[0] >= theta):
        return {"support": False}
    for j, v in enumerate(t, 1):
        if j % 2 == 0 and prefix + 3 * v >= theta:
            return {"support": False}
        triple = max(triple, prefix + 3 * v)
        prefix += v
    data = {"support": True, "sum": str(sigma), "triple_nominal_min": str(triple),
            "triple_at_D": triple <= theta, "triple_at_cap": triple <= CAP}
    if sigma <= Fraction(1, 2):
        return dict(data, route="BV")
    if triple <= CAP:
        return dict(data, route="1.7(1.7)")
    # One explicit intersection of bad half-spaces, independent of the tail length.
    if sigma + 2 * t[0] > 1 and 2 * sigma + 3 * t[0] + ETA > 2:
        h = (max(0, 1 - sigma - t[0]) + t[0]) / 2
        return dict(data, route="fail", gap_h=str(h))

    # Each coloring covers [a,H]. Sweep the interval union without storing 3**r rows.
    third = Fraction(1, 3)
    right = Fraction(0)

    def color(j, a, b):
        nonlocal farthest, next_start
        if a > third:
            return
        if j < len(t):
            v = t[j]
            color(j + 1, a + v, b)
            color(j + 1, a, b + v)
            color(j + 1, a, b)
            return
        c = sigma - a - b
        hi = min((1 - b - 2*c) / 2, 2 - ETA - a - 5*b - 2*c,
                 (2 - a - (5-2*ETA)*b - (2+2*ETA)*c) / (1+2*ETA))
        if a <= right:
            farthest = max(farthest, hi)
        elif a <= hi:
            next_start = min(next_start, a)

    while right < third:
        farthest, next_start = right, third
        color(0, Fraction(0), Fraction(0))
        if farthest == right:
            return dict(data, route="fail", gap_h=str((right + next_start)/2))
        right = farthest
    return dict(data, route="6.3")


def emit_facets(u, theta, rank):
    """Stream a quantifier-free factored representation of the bad polyhedral union."""
    def prefix_row(j, power):
        return [1 if i < j else power if i == j else 0 for i in range(rank)]

    supports = [[[1]*rank, ">", "1/2"]]
    if rank:
        supports.extend([[prefix_row(0, 1), "<=", str(1/u)],
                         [prefix_row(0, 2), "<", str(theta)]])
    for i in range(rank):
        order = [0]*rank
        order[i] = 1
        if i+1 < rank:
            order[i+1] = -1
        supports.append([order, ">", "0"])
        if (i+1) % 2 == 0:
            supports.append([prefix_row(i, 3), "<", str(theta)])
    print(json.dumps({"g":"d", "r":rank, "support_all":supports,
                      "triple_failure_any":[[prefix_row(i, 3), ">", str(CAP)]
                                            for i in range(rank)],
                      "formula":"support_all AND triple_failure_any AND (OR over anchors h: 0<h<=1/3 AND (AND over colors: OR of its four rows))",
                      "row_order":"support and anchors use t1..tr; color rows use h,t1..tr"}))
    print(json.dumps({"anchor_constant":"1/3", "dot":[0]*rank}))
    for subset in product((0,1), repeat=rank):
        if any(subset):
            print(json.dumps({"anchor_constant":"0", "dot":subset}))
    for coloring in product(range(3), repeat=rank):
        rows = []
        for coeffs, op, rhs in FAIL_FACES:
            rows.append([[coeffs[0]] + [coeffs[x+1] for x in coloring], op, rhs])
        print(json.dumps({"color":coloring, "any":rows}))


FAIL_FACES = (((-1,1,0,0), ">=", 0), ((2,0,1,2), ">", 1),
              ((32,32,160,64), ">", 57), ((46,32,146,78), ">", 64))


@lru_cache(maxsize=3)
def gauss(n):
    nodes = []
    for j in range(1, n // 2 + 1):
        x = math.cos(math.pi * (j - .25) / (n + .5))
        for _ in range(12):
            p, q = 1., x
            for k in range(2, n + 1):
                p, q = q, ((2*k-1)*x*q - (k-1)*p) / k
            derivative = n * (p - x*q) / (1 - x*x)
            step = q / derivative
            x -= step
            if abs(step) < 3e-16:
                break
        weight = 2 / ((1-x*x) * derivative**2)
        nodes.extend(((-x, weight), (x, weight)))
    return tuple(nodes)


def integrate(fn, lo, hi, rule):
    if hi <= lo:
        return 0.
    mid, half = (hi + lo)/2, (hi - lo)/2
    return half * math.fsum(w * fn(mid + half*x) for x, w in rule)


def integrate_switch(fn, lo, hi, rule, coarse, depth=0):
    """Resolve the change of lower-bound choice at a positive pq node."""
    value = integrate(fn, lo, hi, rule)
    if depth >= 9 or abs(value-integrate(fn, lo, hi, coarse)) <= 2e-8*(hi-lo) + 1e-14:
        return value
    mid = (lo+hi)/2
    return (integrate_switch(fn, lo, mid, rule, coarse, depth+1)
            + integrate_switch(fn, mid, hi, rule, coarse, depth+1))


class Sieve:
    """Evaluate the cited Jurkat–Richert functions, using (2.5) on unit panels."""
    def __init__(self, mesh):
        self.mesh = mesh
        self.stop = 18
        f = array("d", [0.]) * (self.stop*mesh + 1)
        F = array("d", [2.]) * len(f)
        for left in range(2, self.stop):
            for table, delayed in ((f, F), (F, f)):
                if left == 2 and table is F:
                    continue
                for i in range(left*mesh, (left+1)*mesh, 2):
                    a, b, c = (delayed[j-mesh] / (j-mesh) for j in (i, i+1, i+2))
                    table[i+1] = table[i] + (5*a + 8*b - c)/12
                    table[i+2] = table[i] + (a + 4*b + c)/3
        self.f, self.F = f, F                 # s exp(-gamma) times f(s), F(s)

    def primitive(self, level, t):
        # Signed Buchstab continuation for 1 < level/t < 2; positive part gives f.
        s = level / t
        if s <= 4:
            return 2 * math.log((level-t)/t) / level
        if s >= self.stop:
            return 1 / (EG * t)
        return self.interpolate(s, self.f, self.F) / level

    def interpolate(self, s, values, delayed):
        z = s * self.mesh
        i = min(int(z), len(self.f)-2)
        w = z - i
        a = delayed[i-self.mesh] / (i-self.mesh)
        b = delayed[i+1-self.mesh] / (i+1-self.mesh)
        return ((1-w)*values[i] + w*values[i+1] + w*(1-w)*
                ((1-w)*a - w*b + (2*w-1)*(values[i+1]-values[i])))

    def upper(self, s):
        if s <= 3:
            return 2/s
        if s >= self.stop:
            return 1/EG
        return self.interpolate(s, self.F, self.f) / s

    def gap(self, high, low, t):
        if t <= 0 or low >= self.stop*t:
            return 0.
        return max(0., self.primitive(high, t) - self.primitive(low, t))


def J(u, rule):
    return integrate(lambda t: math.log((1 - 2*t)/t) / (t*(1-t)), 1/u, 1/3, rule)


def projected_lines(v, top, y, theta):
    # r endpoints A*p+B*q+C for the four subset-sum intervals and [y,q].
    r_forms = [(0,0,y), (0,1,0), (-1,-1,v), (-1,-1,top),
               (-1,0,v), (-1,0,top), (0,-1,v), (0,-1,top), (-2,-1,theta)]
    # q=A*p+B; include both p+3q stopping faces and the direct p+q test.
    lines = {(0,y), (1,0), (-1,v), (-1,top), (-1/3,theta/3), (-1/3,BV/3)}
    for (a,b,c), (d,e,f) in combinations(r_forms, 2):
        if b != e:
            lines.add(((d-a)/(b-e), (f-c)/(b-e)))
    p_cuts = {y, v}
    for (a,b), (d,e) in combinations(lines, 2):
        if a != d:
            p = (e-b)/(a-d)
            if y < p < v and y-1e-13 <= a*p+b <= min(p, (theta-p)/3)+1e-13:
                p_cuts.add(p)
    return sorted(lines), sorted(p_cuts)


def triple_loss(sieve, theta, order):
    """Buchstab loss below v, independent of u since v < 1/4. Units X."""
    v, top = parameters(theta)
    y = min(v, top-v)
    if y >= v-1e-14:
        return 0.
    if abs(theta - float(CAP)) < 1e-15:
        # v=top; successful subset sums have zero volume. Take y down to zero.
        return sieve.gap(theta, BV, v)
    q_lines, p_cuts = projected_lines(v, top, y, theta)
    rule = gauss(order)
    coarse = gauss(order//2)

    def price_p(p):
        qmax = min(p, (theta-p)/3)
        if qmax <= y:
            return 0.
        cuts = sorted({y, qmax} | {a*p+b for a,b in q_lines if y < a*p+b < qmax})

        def price_q(q):
            if v <= p+q <= top:
                return 0.
            high, low = theta-p-q, BV-p-q
            intervals = [(v-p-q, top-p-q), (v-p, top-p),
                         (v-q, min(top-q, theta-2*p-q))]
            start = y
            loss = 0.
            for left, right in sorted(intervals):
                left, right = max(y, left), min(q, right)
                if left >= right or right <= start:
                    continue
                if left > start:
                    loss += sieve.gap(high, low, left) - sieve.gap(high, low, start)
                start = right
            if start < q:
                loss += sieve.gap(high, low, q) - sieve.gap(high, low, start)
            # At a positive pq node we may also use its entire BV lower sieve.
            if p+3*q > BV:
                loss = min(loss, max(0., sieve.primitive(high, q)))
            return max(0., loss) / q

        terms = (integrate_switch(price_q, a, b, rule, coarse)
                 if p+3*b > BV+1e-14 else integrate(price_q, a, b, rule)
                 for a,b in zip(cuts, cuts[1:]))
        return math.fsum(terms) / p

    return math.fsum(integrate_switch(price_p, a, b, rule, coarse)
                     for a,b in zip(p_cuts, p_cuts[1:]))


def small_core_price(sieve, theta, rule):
    # Prefix level (1+t)/2. Split the t integral at integer sieve arguments.
    v, _ = parameters(theta)
    if v == 0:
        return 0.
    cuts = {0., v}
    for k in range(2, sieve.stop+1):
        cuts.update(t for t in (theta/(k+1), 1/(2*k+1)) if t < v)
    cuts = sorted(cuts)

    def density(t):
        return (sieve.upper((1-t)/(2*t)) - sieve.upper(theta/t-1)) / t**2

    return max(0., math.fsum(integrate(density, a, b, rule) for a,b in zip(cuts, cuts[1:])))


def result(sieve, u, theta, small, core_small, rule):
    z = 1/u
    v, top = parameters(theta)
    top = min(theta/2, top)
    large = max(0., sieve.gap(theta, BV, z) - sieve.gap(theta, BV, min(z, top)))
    ideal_signed = sieve.primitive(theta, z)
    ideal = max(0., ideal_signed)
    m = max(0., ideal_signed - small - large)
    delta = ideal - m
    # Within each big-p fallback branch, the nested core support is a polytope.
    # Its coefficients agree with the high sharp weights there. Prop. 6.6 works
    # at its effective level; the entire unsplit branch still has the binary price above.
    a = min(z, top)
    b = min(z, theta/2, 57/224)
    def core_gain(t):
        level = 57/64 - 1.5*t
        return 2/t * (1/(BV-t) - 1/(level-t))
    gain = integrate(core_gain, a, b, rule)
    m_core = max(0., ideal_signed - min(small, core_small) - large + gain)
    j = J(u, rule)
    return {"u": u, "theta": theta, "theta_minus": uniform_level(u),
            "m_X": m, "full_X": ideal, "Delta_X": delta, "Delta_f": EG*delta/u,
            "small_price_X": small, "large_price_X": large,
            "m_with_core_X": m_core, "Delta_with_core_X": ideal - m_core,
            "small_core_price_X": core_small, "large_core_gain_X": gain,
            "threshold_K_over_2": K*j, "threshold_2": 4*j}


def records(levels, us, order, mesh):
    sieve = Sieve(mesh)
    rows = []
    for theta in levels:
        small = triple_loss(sieve, theta, order)
        rule = gauss(order)
        core_small = small_core_price(sieve, theta, rule)
        rows.extend(result(sieve, u, theta, small, core_small, rule) for u in us)
    return [{k: round(v, 12) for k,v in row.items()} for row in rows]


def crossing_certificate():
    """Rational, outward-rounded comparison for the strict binary mix at u=4."""
    def log_bounds(x):
        h = (x-1)/(x+1)
        lower = 2*sum(h**(2*k+1)/(2*k+1) for k in range(8))
        return lower, lower + 2*h**17/(17*(1-h*h))

    scale = 10**9
    theta, base = Fraction(113,200), Fraction(1,2)
    v, top = 2*theta-1, (Fraction(57,32)-2*theta)/3
    volume = (v-top/2)**3/3
    price_upper = 2*(theta-base)*volume/((top/2)**3*(base-3*v)*(theta-3*v))
    high_lo = 2*log_bounds(theta/top-1)[0]/theta
    low_hi = 2*log_bounds(base/top-1)[1]/base
    m_floor = math.floor(scale*(high_lo-low_hi-price_upper))
    panels = 512
    width = Fraction(1, 12*panels)
    J_ceil = J_floor = 0
    for i in range(panels):
        t = Fraction(1,4) + i*width
        upper = log_bounds((1-2*t)/t)[1]/(t*(1-t))
        J_ceil += math.ceil(scale*width*upper)
        t += width
        lower = log_bounds((1-2*t)/t)[0]/(t*(1-t))
        J_floor += math.floor(scale*width*lower)
    assert m_floor > 4*J_ceil
    envelope_upper = (Fraction(512,153)*log_bounds(Fraction(103,50))[1]
                      - Fraction(128,57)*log_bounds(Fraction(824,425))[0])
    envelope_ceil = math.ceil(scale*envelope_upper)
    k_exact = Fraction(678273257,10**8)
    kj_floor = math.floor(k_exact*J_floor)
    assert envelope_ceil < kj_floor
    assert 8/Fraction(33,64)**2 > k_exact*Fraction(16,3)*log_bounds(Fraction(2))[1]
    return {"g":"d", "u":"4", "theta":"113/200", "scale":scale,
            "small_price_upper":str(price_upper), "m_lower_numerator":m_floor,
            "four_J_upper_numerator":4*J_ceil, "J_panels":panels,
            "all_targets_outer_rule_m4_upper_numerator":envelope_ceil,
            "KJ4_lower_numerator":kj_floor}


def main():
    parser = argparse.ArgumentParser(description=__doc__)
    mode = parser.add_mutually_exclusive_group()
    mode.add_argument("--at", nargs=2, metavar=("U","THETA"))
    mode.add_argument("--box", nargs="+", metavar="RATIONAL",
                      help="u theta t1 ... tr (r=0 allowed)")
    mode.add_argument("--facets", nargs=3, metavar=("U","THETA","R"),
                      help="stream the affine rows of the exact bad-region union as JSONL")
    mode.add_argument("--check", action="store_true")
    mode.add_argument("--record", action="store_true", help="refresh only regions.json numerics")
    parser.add_argument("--order", default=32, type=int, choices=(8, 16, 24, 32, 48, 64))
    args = parser.parse_args()
    if args.at or args.box or args.facets:
        values = list(map(Fraction, args.at or args.box or args.facets))
        if len(values) < 2:
            parser.error("supply u and theta")
        u, theta = values[:2]
        if not (Fraction(17,5) < u <= 4 and Fraction(1,2) <= theta <= CAP):
            parser.error("3.4 < u <= 4 and 1/2 <= theta <= 153/256")
        if args.facets:
            rank = values[2]
            if rank < 0 or rank.denominator != 1:
                parser.error("rank must be a nonnegative integer")
            emit_facets(u, theta, int(rank))
            return
        if args.box:
            print(json.dumps(box_class(u, theta, values[2:])))
            return
        levels, us = [float(theta)], [float(u)]
    else:
        levels, us = LEVELS, US
    rows = records(levels, us, args.order, 1024)
    if args.record or args.check:
        if OBJECT.is_symlink() or OBJECT.resolve().parent != ROOT or not OBJECT.is_file():
            raise SystemExit("V3 object path check failed")
        obj = json.loads(OBJECT.read_text())
        if obj["id"] != "V3-lower-sieve-level":
            raise SystemExit("V3 object ID mismatch")
        if args.check:
            stored = obj["numerics"]["rows"]
            if len(stored) != len(rows) or any(
                abs(a[k]-b[k]) > 0.00005 for a,b in zip(stored, rows) for k in b
            ):
                raise SystemExit("numeric replay differs")
            for case in obj["checks"]:
                box = box_class(Fraction(case["u"]), Fraction(case["theta"]),
                                list(map(Fraction, case["t"])))
                if box.get("route", "outside") != case["route"]:
                    raise SystemExit(f"box replay differs: {case}")
            if obj["numerics"]["crossing_certificate"] != crossing_certificate():
                raise SystemExit("threshold certificate differs")
            print(json.dumps({"g":"n", "rows":len(rows), "boxes":len(obj["checks"]),
                              "rational_crossing":True}))
        else:
            obj["numerics"] = {"g":"n", "quadrature_order":args.order, "mesh_per_unit":1024,
                               "crossing_certificate":crossing_certificate(), "rows":rows}
            payload = json.dumps(obj, ensure_ascii=False, indent=2) + "\n"
            with NamedTemporaryFile("w", dir=ROOT, prefix=".regions-", encoding="utf-8",
                                    delete=False) as out:
                pending = Path(out.name)
                try:
                    out.write(payload)
                    out.flush()
                    pending.chmod(OBJECT.stat().st_mode & 0o777)
                    pending.replace(OBJECT)
                finally:
                    pending.unlink(missing_ok=True)
    else:
        for row in rows:
            print(json.dumps(row))


if __name__ == "__main__":
    main()
