"""Recount the T21 samples and compare every root. Use --full for individual results."""
import argparse
import csv
import json
import subprocess
import tempfile
from collections import defaultdict
from decimal import Decimal, getcontext
from fractions import Fraction
from pathlib import Path

HERE = Path(__file__).resolve().parent
ARCHIVE = HERE.parent / "T21-factor-polynomial"
TARGETS = (100000, 131072, 510510, 1000000, 1048576, 3000000, 9699690,
           10000000, 67108864, 99999990, 100000000)
CONTROLS = (100000, 1000000, 10000000, 100000000)
U_VALUES = tuple(map(Fraction, ("8", "4", "3", "5/2", "2", "3/2", "6/5", "1")))
getcontext().prec = 90


def cutoff(n, u):
    a, b = u.numerator, u.denominator
    z = int(n ** (b / a))
    target = n ** b
    while (z + 1) ** a <= target:
        z += 1
    while z ** a > target:
        z -= 1
    return z


def recount():
    cases = {(n, cutoff(n, u)): u for n in TARGETS for u in U_VALUES}
    queries = "".join(f"{n} {z} {int(n in CONTROLS)}\n" for n, z in cases)
    with tempfile.TemporaryDirectory() as build:
        exe = Path(build) / "count"
        subprocess.run(["c++", "-std=c++17", "-O2", HERE / "count.cpp", "-o", exe],
                       check=True)
        output = subprocess.run([exe], input=queries, text=True, capture_output=True,
                                check=True).stdout
    counts = {}
    for line in output.splitlines():
        n, z, world, *coefficients = line.split()
        n, z = int(n), int(z)
        counts[n, cases[n, z], world] = list(map(int, coefficients))
    return counts


def pari(lines):
    program = "\n".join(["default(realprecision,96);", *lines, "quit;"])
    result = subprocess.run(["gp", "-fq"], input=program, capture_output=True,
                            text=True, check=True)
    if result.stderr:
        raise RuntimeError(result.stderr)
    return result.stdout.splitlines()


def number(s):
    return Decimal(s.replace(" ", ""))


def all_roots(counts):
    commands, roots = [], {}
    keys = sorted(counts)
    for index, key in enumerate(keys):
        coeff = counts[key]
        order = next(i for i, v in enumerate(coeff) if v)
        roots[key] = [(Decimal(0), Decimal(0))] * order
        commands.append(f"v=polroots(Polrev({coeff[order:]}));"
                        f'for(j=1,#v,print({index},"|",real(v[j]),"|",imag(v[j])));')
    for line in pari(commands):
        index, re, im = line.split("|")
        roots[keys[int(index)]].append((number(re), number(im)))
    return roots


def evaluate(c, a, b):
    re = im = 0
    for coefficient in reversed(c):
        re, im = re*a - im*b + coefficient, re*b + im*a
    return re, im


def derivative(c):
    return [j*c[j] for j in range(1, len(c))]


def certify_disks(coeff, centers, radii):
    # Exact first-order Taylor comparison; nonnegative coefficients bound |P''|.
    d1 = derivative(coeff)
    d2 = derivative(d1)
    disks = []
    for (x, y), radius in zip(centers, radii, strict=True):
        a, b = Fraction(float(x)), Fraction(float(y))
        r = Fraction(radius)
        residual = sum(map(abs, evaluate(coeff, a, b)))
        slope = max(map(abs, evaluate(d1, a, b)))
        curvature = evaluate(d2, abs(a) + abs(b) + r, 0)[0]
        assert slope*r > residual + r*r*curvature/2
        assert a*a + b*b > r*r
        for aa, bb, rr in disks:
            assert (a-aa)**2 + (b-bb)**2 > (r+rr)**2
        disks.append((a, b, r))
    assert len(disks) == len(coeff) - 1


def check_nearest(points, radii, disk_indices, row, csv_row):
    for segment, value_key, point_key, columns in (
        (True, "rho", "nearest", ("nearest_re", "nearest_im")),
        (False, "min_modulus", "nearest_origin", ("origin_re", "origin_im")),
    ):
        scores = []
        for i, (x, y) in enumerate(points):
            projection = min(1, max(0, x)) if segment else 0
            scores.append(((x-projection)**2 + y*y, -y, i))
        squared, _, i = min(scores)
        distance = squared.sqrt()
        radius = radii[disk_indices[i]]
        x, y = points[i]
        csv_point = [Decimal(csv_row[c]) for c in columns]
        for a, b in (row[point_key], csv_point):
            assert (x-a)**2 + (y-b)**2 < radius**2
        assert abs(distance-row[value_key]) < radius
        assert abs(distance-Decimal(csv_row[value_key])) < radius


def limit_root():
    # At u=2 subtract the endpoint term from the one-prime integral.
    # The remaining integral of t^y/(1-t), t in (0,1/2), has Re y > -1.
    root, residual, cusp = pari([
        "q(y)=y+(1-y)*2^(-y)*(1+y*hypergeom([1,1+y],[2+y],1/2)/(2*(1+y)));",
        "r=solve(y=-56/100,-55/100,q(y));",
        "j=intnum(t=0,[+oo,1+r],exp(-(1+r)*t)/(1-exp(-t)/2));",
        "print(r); print(r+(1-r)*2^(-r)*(1+(r/2)*j));",
        "print((1-r)^2/(2*gamma(2+r)*(2^(r-1)/gamma(1+r)*q'(r))));",
    ])
    with (ARCHIVE / "integer-limit.csv").open() as stream:
        row = next(r for r in csv.DictReader(stream) if Decimal(r["u"]) == 2)
    root, residual, cusp = map(number, (root, residual, cusp))
    assert abs(residual) < Decimal("1e-80")
    assert abs(root - Decimal(row["nearest_re"])) < Decimal("2e-14")
    assert abs(Decimal(row["nearest_im"])) < Decimal("1e-20")
    return root, residual, cusp


def main(full):
    counts = recount()
    roots = all_roots(counts)
    reference = json.loads((ARCHIVE / "zeros.json").read_text(), parse_float=Decimal)
    expected = {(r["N"], Fraction(r["u"]), r["world"]): r for r in reference}
    with (ARCHIVE / "nearest.csv").open() as stream:
        nearest = {(int(r["N"]), Fraction(r["u"]), r["world"]): r for r in csv.DictReader(stream)}
    assert len(expected) == len(reference) and counts.keys() == expected.keys()
    assert nearest.keys() == counts.keys()
    stats = defaultdict(lambda: [0, 0, 0, Decimal(0), Decimal(0)])
    for key in sorted(counts):
        n, u, world = key
        coeff, actual, row = counts[key], roots[key], expected[key]
        order = next(i for i, c in enumerate(coeff) if c)
        assert coeff == row["coefficients"] and cutoff(n, u) == row["z"]
        assert row["order"] == order and len(actual) == len(coeff)-1
        assert row["zeros"][:order] == [[0, 0]]*order and row["radii"][:order] == [0]*order
        centers = row["zeros"][order:]
        radii = row["radii"][order:]
        certify_disks(coeff[order:], centers, radii)
        binary = [(Decimal.from_float(float(a)), Decimal.from_float(float(b))) for a, b in centers]
        disk_indices = []
        s = stats[n]
        s[0] += 1
        s[1] += len(actual)
        s[2] += order
        for x, y in actual[order:]:
            gaps = [((x-a)**2 + (y-b)**2).sqrt() for a, b in binary]
            i = min(range(len(gaps)), key=gaps.__getitem__)
            assert gaps[i] < radii[i] and i not in disk_indices
            disk_indices.append(i)
            s[3] = max(s[3], gaps[i])
            s[4] = max(s[4], gaps[i]/radii[i])
        assert len(disk_indices) == len(centers)
        assert order == int(nearest[key]["order"]) and row["z"] == int(nearest[key]["z"])
        check_nearest(actual[order:], radii, disk_indices, row, nearest[key])
        if full:
            print(json.dumps(dict(N=n, u=str(u), z=row["z"], world=world, coefficients=coeff,
                                  roots=[(str(x), str(y)) for x, y in actual])))
    print("N polynomials roots zero_multiplicity max_center_error max_error/radius")
    for n, (polys, total, zero, worst, fraction) in sorted(stats.items()):
        print(f"{n} {polys} {total} {zero} {worst:.7E} {fraction:.7E}")
    root, residual, cusp = limit_root()
    print(f"u=2 root {root}\nquadrature residual {residual:.3E}\ncusp coefficient {cusp:.18f}")


if __name__ == "__main__":
    parser = argparse.ArgumentParser(description=__doc__)
    parser.add_argument("--full", action="store_true", help="print all coefficients and roots")
    main(parser.parse_args().full)
