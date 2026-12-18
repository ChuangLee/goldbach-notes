"""X132 independent exact checks. Run with Python 3, no dependencies."""
from collections import defaultdict
from fractions import Fraction as Q
from itertools import combinations, product
from math import comb, isqrt
import json


def curves():
    # Coordinates are independent. If the first flux coefficient depends only
    # on a(y) and the second only on b(x), both columns have divergence zero.
    sample = [Q(3, 4), Q(1), Q(7, 6), Q(4, 3)]
    def test(D, N, m, n):
        energies = set()
        for a, b in product(sample, repeat=2):
            weight = (D * a + b) / (D + 1)
            gxx, gyy = a / weight, b / weight
            assert weight * gxx == a and weight * gyy == b
            energies.add((m * m - N) * gxx + n * n * gyy)
        assert (len(energies) == 1) == (m * m - D * n * n == N)
        if len(energies) == 1:
            assert energies == {(D + 1) * n * n}
        return len(energies) == 1

    pell = []
    m, n = 1, 0
    for _ in range(10):
        assert test(2, 1, m, n) and not test(2, 1, m + 1, n)
        assert n % 2 == 0
        pell.append([m, n, 3 * n * n])
        m, n = 3 * m + 4 * n, 2 * m + 3 * n
    for (a, b, _), (c, d, _), (e, f, _) in combinations(pell, 3):
        assert (a - c) * (d - f) != (b - d) * (c - e)
    assert test(13, 1, 649, 180)
    finite = {}
    for N in [1, 3, 9, 15, 45, 945]:
        pts = set()
        for n in range(-N, N + 1):
            m = isqrt(N + n * n)
            if m * m == N + n * n:
                pts.update([(m, n), (-m, n)])
        assert len(pts) == 2 * sum(N % a == 0 for a in range(1, N + 1))
        assert all(test(1, N, m, n) for m, n in pts)
        finite[N] = len(pts)
    return dict(pell_m_n_twice_energy=pell, triples_checked=comb(len(pell), 3),
                d13=[649, 180], positive_odd_N_counts=finite)


def rational():
    # Direct second derivative in u=cos(z). Independent of U,V,W splitting.
    delta = Q(1, 19)
    faces = [Q(a, 9) for a in (-9, -5, -2, 0, 3, 8, 9)]
    checked, count = 0, {}
    for n in [0, 1, 2, 4, 5, 9, 12, 16]:
        for u in faces:
            a = 1 + delta*u
            b = 1 + 2*delta*u
            f = a**n * b
            f1 = n*delta*a**(n-1)*b + 2*delta*a**n
            f2 = n*(n-1)*delta**2*a**(n-2)*b + 4*n*delta**2*a**(n-1)
            direct = ((1-u*u)*f2 - u*f1) / f
            U = -2*delta*u/b
            W = delta**2*(1-u*u)/a**2
            V = -delta*u/a - W + 4*delta**2*(1-u*u)/(a*b)
            assert direct == U + n*V + n*n*W
            checked += 1
        # Toy F(x,s)=x-s^2. The free wire w is truncated only for this check.
        states = []
        for k, d, s, w in product((-1, 1), (-1, 0, 1), range(-5, 6), range(-3, 4)):
            p = n * k
            x = d * p * k
            if (d * (d-k) or (k-d)*s or (k-d)*w or (k-d)*x or k*x - s*s):
                continue
            states.append([k, p, d, s, w])
        roots = sum(s*s == n for s in range(-5, 6))
        assert len(states) == 2 + 2 * roots * 7
        count[n] = len(states)
    return dict(delta=str(delta), derivative_identities=checked,
                toy="x=s^2, |s|<=5, |w|<=3", finite_witness_counts=count)


def gaussian_add(x, y):
    return x[0]+y[0], x[1]+y[1]


def gaussian_mul(x, y):
    return x[0]*y[0]-x[1]*y[1], x[1]*y[0]+x[0]*y[1]


def scaled(a, x):
    return a*x[0], a*x[1]


def switch():
    # Dictionary key is (Fourier-x, Fourier-y, degree in the jump strength).
    zero = (0, 0)
    def advance(p):
        out = defaultdict(lambda: zero)
        for (x, y, d), z in p.items():
            out[x, y, d] = gaussian_add(out[x, y, d], scaled(x*x+y*y, z))
            for a, b in [(1, 0), (-1, 0), (0, 1), (0, -1)]:
                k = (x+a, y+b, d+1)
                out[k] = gaussian_add(out[k], z)
        return {key: value for key, value in out.items() if value != zero}

    jets = [defaultdict(lambda: zero) for _ in range(5)]
    for sign in (-1, 1):
        p = [{(1, 1, 0): (1, 0), (0, 0, 0): (-1, 0),
              (1, 0, 0): (0, sign), (0, 1, 0): (0, -sign)}]
        for _ in range(4):
            p.append(advance(p[-1]))
        for n in range(5):
            for j in range(n+1):
                # (-i)^j i^(n-j) = (-1)^j i^n
                c = sign * (-1)**j * comb(n, j)
                phase = [(1, 0), (0, 1), (-1, 0), (0, -1)][n % 4]
                for (x, y, d), z in p[j].items():
                    for (xx, yy, dd), zz in p[n-j].items():
                        k = x-xx, y-yy, d+dd
                        term = gaussian_mul(z, (zz[0], -zz[1]))
                        jets[n][k] = gaussian_add(jets[n][k], scaled(c, gaussian_mul(phase, term)))
    out = [{k: v for k, v in jet.items() if v != zero} for jet in jets]
    assert out[:4] == [{}, {}, {}, {}]
    assert out[4] == {(1, -1, 1): (0, -32), (-1, 1, 1): (0, 32)}
    return dict(original="2i times the state", raw_denominator="4*2^order",
                nonzero_terms=[[[*k, *v] for k,v in sorted(jet.items())] for jet in out],
                fourth_density_difference="alpha*sin(x-y)")


def rank_products(k, p=1009):
    # Mod-p rank of a family of product polynomials with coefficients in Z[i].
    # A full rank minor in this field is also nonzero over C.
    i = next(i for i in range(p) if (1+i*i) % p == 0)
    def forms(s):
        return {(1, 0): (1-s*s) % p, (0, 1): i*(1+s*s) % p, (0, 0): 2*s % p}

    def mul(A, B):
        C = defaultdict(int)
        for (x, y), v in A.items():
            for (xx, yy), w in B.items():
                C[x+xx, y+yy] += v*w
        return {a: b % p for a, b in C.items()}

    basis = []
    for s in range(2*k+1):
        m = {(0, 0): 1}
        for _ in range(k):
            m = mul(m, forms(s))
        basis.append(m)
    cols = [(a, b) for a in range(2*k+1) for b in range(2*k+1-a)]
    pivots = {}
    for a, f in enumerate(basis):
        for g in basis[a:]:
            prod = mul(f, g)
            row = [prod.get(c, 0) for c in cols]
            for j in range(len(row)):
                if not row[j]:
                    continue
                if j not in pivots:
                    inv = pow(row[j], p-2, p)
                    pivots[j] = [(v*inv) % p for v in row]
                    break
                factor = row[j]
                row = [(v - factor*w) % p for v, w in zip(row, pivots[j])]
    assert len(pivots) == (k+1)*(2*k+1)
    return len(pivots)


def sphere():
    # Evaluate harmonic test P = sum c_r (2q(r).x)^k on q(z).
    # All real and imaginary parts are integers in these contractions.
    r_values = [-4, -1, 2, 3]
    coeff = [3, -4, 1, -2]
    points = 0
    for k in [1, 2, 3, 4, 5, 11, 37]:
        for z in range(-3, 5):
            terms = list(zip(r_values, coeff))
            f, fp, fpp = [sum(c*(-1)**k*(z-r)**(2*k-j) for r,c in terms)
                           * [1,2*k,2*k*(2*k-1)][j] for j in range(3)]
            g, gp, gpp = [sum(c*r**j*(1+r*z)**(2*k-j) for r,c in terms)
                           * [1,2*k,2*k*(2*k-1)][j] for j in range(3)]
            grad = sum(c*d*k*k*(-(z-r)**2)**(k-1)*((1+s*z)**2)**(k-1)*2*(1+r*s)**2
                       for (r, c), (s, d) in product(terms, repeat=2))
            assert (2*k-1)*grad == (2*k-1)*fp*gp - k*(f*gpp + fpp*g)
            assert (2*k-1)*grad + k*(f*gpp+fpp*g+2*fp*gp) == (4*k-1)*fp*gp
            # 2q, 2q', 2q'' in (x, imaginary y coefficient, z).
            q = (1-z*z, 1+z*z, 2*z)
            qp = (-2*z, 2*z, 2)
            qpp = (-2, 2, 0)
            def dot(a,b):
                return a[0]*b[0] - a[1]*b[1] + a[2]*b[2]
            assert [dot(a,b) for a,b in [(q,q),(q,qp),(q,qpp),(qp,qp),(qp,qpp),(qpp,qpp)]] == [0,0,-4,4,0,0]
            # For ambient dimension 3, Delta(R^2 H_j)=(20+8j) R H_j if H_j is harmonic.
            assert (20+8*k)*dot(q,q)*f == 0
            points += 1
    # Distinct monic factors, exact equal magnitude at every real input.
    def one_photo(signs):
        v = [(1, 0)]
        for j,s in enumerate(signs,1):
            v = [gaussian_add(gaussian_mul(a, (0, j*s)), b)
                 for a,b in zip(v+[(0, 0)],[(0, 0)]+v)]
        return tuple(v)
    polynomials = {one_photo(s) for s in product((-1,1), repeat=7)}
    assert len(polynomials)==128
    squared = set()
    for poly in polynomials:
        z = [(0,0)]*(2*len(poly)-1)
        for j,a in enumerate(poly):
            for l,b in enumerate(poly):
                z[j+l]=gaussian_add(z[j+l],gaussian_mul(a,(b[0],-b[1])))
        squared.add(tuple(z))
    assert len(squared)==1
    return dict(exact_gradient_tests=points, scalar_products_mod_1009={k:rank_products(k) for k in range(8)},
                one_photo_distinct=len(polynomials), one_photo_squared=len(squared))


if __name__ == "__main__":
    print(json.dumps({f.__name__: f() for f in (curves, switch, sphere, rational)},
                     ensure_ascii=False, indent=2))
