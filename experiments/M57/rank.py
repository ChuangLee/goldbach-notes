"""M57. Exact two-sided recurrences, finite bounds and coefficient experiments."""
import argparse
from decimal import Decimal as D, localcontext
from fractions import Fraction as Q
import json
from math import comb, factorial
from pathlib import Path


def rate(s, terms=24):
    """Enclose gamma * integral_{1/2}^1 P/(P-x+x^2) dx, using positive terms."""
    assert 0 <= s <= Q(1, 4)
    P = (1 + 2*s)**2
    gamma = 1 - 2*s
    lo = gamma * sum(Q(factorial(i)**2, 2*factorial(2*i+1))/P**i for i in range(terms))
    t = Q(1, 4)/P
    return lo, lo + gamma*t**terms/(2*(1-t))


def coefficients(X, s, last, one=Q(1)):
    """Divide both series by exp(-2 beta X). At index i return depth i and rank i+1."""
    P = (one + 2*s)**2
    c = (one - 2*s)*X
    v = one/P
    prev = before = weight = response = 0*one
    A = B = one
    for i in range(last+1):
        weight = (A + weight)/2
        response = (B + response)/2
        yield weight, response
        prev, A = A, ((c+i*v)*A - (i-1)*v*prev)/(i+1)
        before, B = B, (((2-v)*i-c)*B - (i-1)*before)/(i+1)


def direct(weights, j):
    if j == 0:
        return sum(weights)
    return sum((-1)**m*comb(j-1, m)*v for m, v in enumerate(weights[:j]))


def histogram(rows, U, M):
    """Signed weights and rational coordinates. Index j denotes the (j+1)-st smallest.

    Positive ranks include layers 3..M only. The minimum uses all layers and the
    higher-layer tail is left to (6). Keep the sign until the end of the stream.
    """
    h = 2*(M+2)
    if M < 1 or U < 4*h:
        raise ValueError('need M>=1 and U>=4h')
    v = [Q(0)]*M
    for mass, coords in rows:
        t = sorted(map(Q, coords))
        if not t or t[0] <= 0 or len(set(t)) != len(t) or sum(t) != 1:
            raise ValueError('expected distinct positive coordinates summing to one')
        if U*t[0] <= 1:
            continue
        for j, x in enumerate(t if 3 <= len(t) <= M else t[:1]):
            if h*x > 1:
                break
            if 2*h*x > 1:
                v[j] += Q(mass)
    return v


def finite():
    """Positive rational margins, valid throughout X >= 2^41, a=2. See RESULTS."""
    s = Q(1, 512)
    lo, hi = rate(s, 12)
    xi = s*s/4
    L = 2**41
    # log X / X decreases on X>=L, log(2)<1. Compare each positive term to exp(-margin*X).
    losses = dict(
        mass=3*s-Q(12, L),
        sieve=s*s/2-(2/xi+36+3*41)/L,
        rows=2-Q(19+2*41, L),
        bit=lo-Q(3, 5)-Q(18+3*41, L))
    assert all(v > 0 for v in losses.values())
    return dict(a=2, s=str(s), xi=str(xi), min_log_U=L, certified_exponent='3/5',
                beta_interval=[str(lo), str(hi)], margins={k:str(v) for k,v in losses.items()},
                event='min>1/U, 3<=k<=ceil(8 log U), order j+1 in (1/(2h),1/h]',
                h='2*(ceil(8 log U)+2)', j='some integer 1..ceil(8 log U)-1')


def decimal(q):
    return D(q.numerator)/q.denominator


def experiment(X, inv, prec=75, save=False):
    """Numerical profiles at fixed integer X. Never round weights before the rank transform."""
    with localcontext() as ctx:
        ctx.prec = prec
        lo, hi = rate(Q(1, inv), 2*prec)
        beta = decimal((lo+hi)/2)
        scale = (-2*beta*X).exp()
        M = 8*X
        w, q = map(list, zip(*coefficients(X, D(1)/inv, M, D(1))))
        w = [v*scale for v in w]
        q = [v*scale for v in q]
        poisson = (-D(X)).exp()
        cdf = price = net_price = D(0)
        signed = D(0)
        suffix = []
        for v in reversed(w):
            signed += v
            suffix.append(signed)
        suffix.reverse()
        for i, v in enumerate(w):
            cdf += poisson
            price += abs(v)*cdf
            net_price += abs(suffix[i])*poisson
            poisson *= D(X)/(i+1)
        neg = [i for i,v in enumerate(w) if v < 0]
        j = max(range(1, M+1), key=lambda n: abs(q[n-1]))
        norm_ratio = sum(v*v for v in q[:M])/scale
        assert norm_ratio <= 1 + D('1e-18')
        def num(v):
            return format(v, '.15E')
        out = dict(log_U=X, s='1/'+str(inv), M=M, beta=num(beta), weight_sum=num(sum(w)),
                   negative_mass=num(sum((-w[i] for i in neg), D(0))), first_negative=neg[0] if neg else None,
                   peak_rank=j, max_abs_q=num(abs(q[j-1])), l2_squared_over_bound=num(norm_ratio),
                   observed_exponent=num(-abs(q[j-1]).ln()/X), cost_by_depth=num(price),
                   cost_by_order=num(net_price), index='depth m=0..M, q positive rank j=1..M')
        if save:
            out.update(depth=list(map(str,w)), order=list(map(str,suffix)), response=list(map(str,q[:M])))
        return out


def report():
    table = []
    for inv in [16, 32, 64, 128, 256, 384, 512, 1024, 8192, 0]:
        lo, hi = rate(Q(1, inv) if inv else Q(0), 28)
        table.append(dict(s='1/'+str(inv) if inv else '0 (limit)', lower=str(lo),
                          upper=str(hi), approx=float(lo), information=2*float(lo)-1))
    sample = list(coefficients(12, Q(1, 32), 48))
    w = [r[0] for r in sample]
    assert all(direct(w, j) == sample[j-1][1] for j in range(1, 50))
    return dict(finite=finite(), rates=table, exact=dict(X=12, s='1/32', ranks=49,
                common_factor_removed='exp(-2 beta X)',
                depth=[str(x) for x in w[:9]], response=[str(row[1]) for row in sample[:9]]),
                profiles=[experiment(X, inv) for inv in (16, 64, 512) for X in (16, 64, 256, 1024)])


if __name__ == '__main__':
    cli = argparse.ArgumentParser(description=__doc__)
    cli.add_argument('--weights', nargs=2, type=int, metavar=('X', 'INVERSE_S'))
    cli.add_argument('--precision', type=int, default=75)
    opt = cli.parse_args()
    if opt.weights:
        X, inv = opt.weights
        if X <= 0 or inv < 4 or opt.precision < 24:
            cli.error('need X>0, inverse_s>=4, precision>=24')
        print(json.dumps(experiment(X, inv, opt.precision, True)))
    else:
        path = Path(__file__).with_name('rank.json')
        path.write_text(json.dumps(report(), indent=2)+'\n')
        print(path.name)
