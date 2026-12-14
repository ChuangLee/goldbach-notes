"""A positive rough-profile adversary. No individual arithmetic rows are assumed."""
import math
import cmath
from fractions import Fraction as Q
from math import comb, exp, factorial, log, log1p, sqrt
from layers import entropy, reference


def laguerre(j, a):
    return sum(comb(j, i)*(-a)**i/factorial(i) for i in range(j+1))


def stencil(k):
    """e^a times the change of multiplier as a polynomial in a, exactly."""
    assert k >= 2
    return [Q((-1)**(k+i)*comb(k-2, i), factorial(i)) for i in range(k-1)]


def gate(u):
    if u <= 4:
        return 0.
    if u >= 6:
        return 1.
    return log((u-1)/3)/log(5/3)


def poisson(a, n):
    return exp(-a)*a**n/factorial(n)


def moments(A, u):
    # p(z) = sum_{j>=0} A_{j+1}(u)(z-1)^j. Only k<u can contribute.
    return [math.fsum((-1)**(j-r)*comb(j, r)*A[j+1][u]
                      for j in range(r, u-1)) for r in range(u-1)]


def survival(p, a):
    return 1-math.fsum(q*sum(poisson(a, j) for j in range(r))
                       for r,q in enumerate(p))


def hbound(a, v):
    """Upper bound by E[r^(X-M)]; minimize with r in (0,1]."""
    r = min(1., sqrt(a/log(v))) if v > 1 else 1.
    return min(1., exp((r-1)*log(v)+a*(1/r-1)))


def btrans(a, z):
    """Borel transform of model minus reference, r0=a+1."""
    return (1+a)/z + (cmath.exp(-a*z/(1+z))/(1+z)-1)/(z*z)


def binary_js(p, q):
    """Equal priors. Stable for nearby, strictly interior Bernoulli laws."""
    assert 0 < q <= p < 1
    def term(x, y):
        d = (x-y)/(x+y)
        return x*log1p(d) + y*log1p(-d)
    return (term(p,q)+term(1-p,1-q))/2


def forge(A, a, end):
    d = {k:(-1)**k*exp(-a)*laguerre(k-2, a) for k in range(2, end)}
    m = {k:1+v for k,v in d.items()}
    rows, paid, worst, neg = [], 0., 0., 0.
    semiprimes = {}
    for u in range(3, end+1):
        base = math.fsum(A[k][u] for k in range(1, u))
        p = moments(A, u)
        neg = min(neg, min(p))
        Z = survival(p, a)
        change = gate(u)*Z
        C = {k:m[k]*A[k][u] for k in range(2, u)}
        C[2] += change
        if u in (4,5):
            semiprimes[u] = C[2]
        residual = sum(abs(C[k]-m[k]*A[k][u]) for k in C)
        paid += residual
        total = math.fsum(C.values())
        error = abs(total - (base - (1-gate(u))*Z))
        worst = max(worst, error)
        assert abs(residual-change)<1.e-11 and min(C.values())>=0
        assert abs(sum(p)-1)<1.e-9 and error<1.e-9
        if u in (3,4,5,6,8,12,16,24,32,48,64):
            rows.append(dict(u=u, ordinary=round(base,9), shadow=round(total,9),
                             D=round(residual,9), accumulated=round(paid,9),
                             C2=round(C[2],9), Z_upper=round(hbound(a, u-1),9)))
    excess = survival(moments(A,5), a)/log(5/3)
    tagged = math.fsum(m[j+1]*A[j][18] for j in range(1,18)) + excess
    extra18 = tagged - math.fsum(A[j][18] for j in range(1,18))
    prob = sum(w*poisson(a,j) for j,w in enumerate(moments(A,18)))
    assert abs(extra18-excess-prob)<1e-10
    mass = math.fsum(m[k]*A[k][24] for k in range(3,19))
    gap = (extra18-6*moments(A,6)[0])*log(4/3)
    # Two threshold readings suffice to remove all semiprime marks.
    semi_mass = semiprimes[5]-semiprimes[4]
    assert abs(semi_mass/log(4/3)-m[2]-excess) < 1.e-10
    coin = (tagged*log(4/3)-semi_mass)/(4*mass)
    cap = coin-gap/(4*mass)
    return dict(a=a, G=0, tagged_extra=round(excess,12),
                repair_mass=mass, JS_floor_nats=gap**2/(32*mass**2),
                single_bit=dict(semiprime_mass=semi_mass, old=coin, repaired_max=cap,
                                JS_floor_nats=binary_js(coin,cap)),
                tagged_18=round(tagged,12), extra_18=round(extra18,12), m=[round(m[k],12) for k in range(2, 12)],
                entropy23=round(entropy(m[2],m[3]),12),
                predicted_rate=round(2*sqrt(a),12), worst_closure=worst,
                min_inverted_probability=neg, grid=rows)


def output():
    A = reference(64, bins=1024)
    r4, r5 = moments(A,5)[0], moments(A,6)[0]
    gap = r4/log(5/3)-6*r5
    delta = log(4/3)*gap
    mass_upper = 2*sum(A[k][24] for k in range(3,19))
    return dict(k_from=2, tag18=dict(rho4=r4, rho5=r5, ordinary=sum(A[j][18] for j in range(1,18)),
                minimum_bins=dict(semiprime=[4,5], high_layers=[3,18], through=24),
                bit_rule="uniform i in 1..4, output int(i <= number of qualified marks)",
                ceiling_extra=6*r5, uniform_extra=r4/log(5/3), gap=gap,
                unnormalized_gap=delta, mass_upper=mass_upper,
                JS_floor_nats=delta**2/(32*mass_upper**2)), class_of_witness="limiting minimum-factor profiles",
                delta_times_exp_a={k:list(map(str,stencil(k))) for k in range(2,13)},
                adversaries=[forge(A, a, 64) for a in (0.01, 0.25, 2., 10., 32.)])


if __name__ == '__main__':
    import json
    print(json.dumps(output(),indent=2))
