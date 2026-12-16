"""Exact bounds for RENEWAL.md. Run after twoscale.py, no third-party imports."""
from fractions import Fraction as F
from math import factorial
from twoscale import dickman, bd
import json, pathlib, sys


def log_bounds(x, steps=12):
    assert x >= 1
    y = (x-1)/(x+1)
    lo = sum(2*y**(2*j+1)/(2*j+1) for j in range(steps))
    hi = lo + 2*y**(2*steps+1)/(2*steps+1)/(1-y*y)
    return lo,hi


def run():
    D,u,d,a,w = F(1,3), F(1,20), F(1,15), F(1,2000), F(1,12)
    M = d+6*a
    c = D-M
    gamma = F(1,256)
    rho = dickman()
    kap = F(1,factorial(10))
    Eu = rho(D/u-1)/D + rho(D/u)/u
    assert Eu < F('.00022')
    assert 0 < a < u < d < M < w and M < 2*u and 2*d > M
    assert F('1.2')*log_bounds(F(2))[1]+F('1.2')-F('.36')*4 < F('.60')
    assert log_bounds(F(5,3))[1] < F('.6')
    def low(e,cap,lo,hi):
        x,y,h = lo/e,hi/e,cap/e
        assert x>=10 and x >= h >= 1
        err = rho(x-1)/x + max(F('3.2'),F('.36')*(y-h)+F('.6'))*rho(h)
        return (1-2*(kap+err))/e
    alpha_max = (1+2*kap)/u/low(d,D-d,1-d,1-u)
    assert 0 < alpha_max < F('1.4')
    n = 16
    special = F('1.99')
    prices = []
    for i in range(n):
        left = d+(w-d)*i/n
        right = d+(w-d)*(i+1)/n
        z = low(right,D-right,1-right,1-left)
        assert z>0
        prices.append(special*z*log_bounds(right/left)[0])
    upper_mass = 1/u - (1-Eu)*(1-2*kap)/u*log_bounds(d/u)[0]-sum(prices)
    lower_mass = ((1-Eu)/u-48*gamma-(1+2*kap)/u*log_bounds(d/u)[1]
                  -special*(1+2*kap)/d*log_bounds(w/d)[1])
    assert 7 < lower_mass < upper_mass < F('9.25')
    steps = int(d/a)+1
    g0 = 1 - steps*rho(6) - log_bounds(M/u)[1]
    assert steps==134 and g0>F('.665')
    avail = low(d,c,1-M,F(1))
    assert avail>F('14.24')
    ratio = upper_mass / (g0*avail)
    assert 0 < ratio < F('.976')
    assert 1-Eu-special > -1 and 1-Eu-511*gamma > -1
    layers = max(j + int((1-j*a)/d) for j in range(1,int(M/a)+1))
    assert layers==152
    return dict(d=str(d),a=str(a),u=str(u),M=str(M),n=n,stopping_steps_upper=steps,
                alpha_upper=bd(alpha_max),mass_lower=bd(lower_mass,upper=False),
                mass_upper=bd(upper_mass),available_lower=bd(avail,upper=False),
                g0_lower=bd(g0,upper=False),graft_abs_upper=bd(ratio),
                price_lower=bd(sum(prices),upper=False),
                prices_lower=[bd(x,upper=False) for x in prices],
                max_layers=layers)


if __name__=='__main__':
    out = run()
    if sys.argv[1:] == ['--verify']:
        assert out == json.loads(pathlib.Path(__file__).with_suffix('.json').read_text())
        print('ok')
    else:
        print(json.dumps(out,indent=2))
