"""Rational checks for TWOSCALE.md. Python 3 standard library only."""
from fractions import Fraction as F
from math import comb, factorial
from decimal import Decimal, localcontext
import json, pathlib, sys


def dickman(step=18000, scale=10**22):
    # B[j]/scale is an upper bound at j/step by the left Riemann sum.
    B = [scale] * (step+1)
    total = step * scale
    for j in range(step+1, 20*step+1):
        upper = (total+j-1)//j
        B.append(upper)
        total += upper - B[j-step]

    def at(x):
        assert 0 <= x <= 20
        return F(B[int(F(x)*step)], scale)
    return at


def boost_lower(n=12):
    ans = F(0)
    for j in range(n//2+1, n):
        size = sum((-1)**i*comb(j,i)*max(n-j-i,0)**(j-1)
                   for i in range(j+1))
        ans += F(j**j * size, factorial(j) * n**(j-1))
    return ans


def bd(value, places=12, upper=True):
    n = 10**places
    sign = -1 if upper else 1
    approx = sign * ((value * n * sign) // 1)
    with localcontext() as ctx:
        ctx.prec = max(30, len(str(abs(approx)))+3)
        return format(Decimal(approx)/n, f'.{places}f')


def run():
    rho = dickman()
    D, d, u, c = F(1,3), F(1,30), F(1,20), F(1,5)
    assert c == D - 4*d
    E = lambda x, y: rho(y/x - 1)/y + rho(y/x)/x
    Eu, Ed, Ec = E(u,D), E(d,D), E(d,c)
    at_prime = rho(1/u-1) + (F(3,5)*rho(D/u)+rho(1/u-2))/u
    assert Eu < F('.00022') and Ed < F('.000000004') and Ec < F('.0024')
    assert at_prime < F('.000031')
    lower = boost_lower()
    gamma = F(1,256)
    assert lower > F('.0421') and gamma*lower/2 > F('.000082')
    loss = 1 - 2*Eu - gamma*(2**9-1)
    assert loss > -1
    norm = 1 - 2*at_prime + gamma*lower/2
    assert norm > F('1.000020')
    assert (1+Ed)/norm < F('.99999')
    kap = F(1, factorial(10))
    log_lo = sum(F(2, (2*i+1)*3**(2*i+1)) for i in range(6))
    log_hi = log_lo + F(2, 13*3**13)*F(9,8)
    L,R = F('.6931'), F('.6932')
    assert L < log_lo < log_hi < R
    graft = sum((r-1)*L**r/factorial(r) for r in range(2,5))
    a = (1-2*kap)*(1-Ed+(1-Ec)*graft)/d
    b_up = 1/u/(a-1/u)
    rem = (1+2*kap)/(1-2*kap)/(1-Ec) * sum(R**j/factorial(j) for j in range(1,4))
    assert a > 2/u and 0 < b_up < 1 and 0 < rem < 1
    assert (1-Eu)/(2*u) - 2*gamma*12 > 0
    assert all(r*(d/2) + (32-r)*d >= 1 for r in range(5))
    return dict(
        n_per_unit=18000, integer_scale=10**22,
        dickman_upper={str(x):bd(rho(x),18) for x in
            (5,6,F(17,3),F(20,3),9,10,18,19)},
        product_loss_upper=dict(u=bd(Eu),d=bd(Ed),graft=bd(Ec)),
        at_prime_loss_upper=bd(at_prime),
        boost_q_lower=bd(lower,upper=False),
        boost_at_prime_lower=bd(gamma*lower/2,upper=False),
        core_nonprime_lower=bd(loss,upper=False),
        normalization_lower=bd(norm,upper=False),
        all_nonprime_abs_upper=bd((1+Ed)/norm),
        normalized_mass_lower=bd(a,upper=False),
        b_upper=bd(b_up),
        R_upper=bd(rem),
        residual_with_two_selected='zero by support',
        max_single_layers=31,
    )


if __name__ == '__main__':
    out = run()
    if sys.argv[1:] == ['--verify']:
        assert out == json.loads(pathlib.Path(__file__).with_suffix('.json').read_text())
        print('ok')
    else:
        print(json.dumps(out, ensure_ascii=False, indent=2))
