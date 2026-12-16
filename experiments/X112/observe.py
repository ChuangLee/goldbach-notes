"""Replay X112. All decisions are parameterized by the actual hypothesis.
python3 -B experiments/X112/observe.py
python3 -B experiments/X112/observe.py --request file.json
For the models use strings for rationals, e.g. "3/4".
"""
from __future__ import annotations

import argparse
from fractions import Fraction as F
import json
from math import comb, factorial
from pathlib import Path
import sys


def series(mode, sigma, power=None):
    """Test H under the declared analytic data. Power is the allowed exponent."""
    if mode not in {'strip', 'continued', 'square_root'}:
        raise ValueError('mode must be strip, continued or square_root')
    s = F(sigma)
    if not F(1, 2) < s < 1:
        raise ValueError('1/2 < sigma < 1 required')
    a = None if power is None else F(power)
    cut = 2 * (1 - s)
    common = dict(sigma=str(s), threshold=str(cut), mode=mode,
                  power=str(a) if a is not None else None)
    if a is not None and a < 1 - s:
        # Every n <= Y that receives weight is counted under at least one prime.
        return dict(**common, decision='incompatible', reason='PNT lower mass',
                    source='EULER.md')
    if a is not None and a <= cut:
        return dict(**common, decision='transfer',
                    scope='all fixed admissible affine patterns, bounded tables',
                    source='EULER.md')
    start = max(F(1, 4), (1 - s) / a) if a is not None else F(1, 4)
    # Decide start < 1/(1+e) using rational nested intervals around e.
    if mode == 'square_root':
        j = 3
        while True:
            left = sum((F(1, factorial(i)) for i in range(j+1)), F(0))
            right = left + F(1, j * factorial(j))
            if start < 1/(1+right) or start >= 1/(1+left):
                break
            j *= 2
        if start < 1/(1+right):
            tau = (start + 1/(1+right)) / 2
            scope = 'B+B empty on any prescribed fourfold-spaced sequence'
        else:
            tau = (start + F(1, 2)) / 2
            scope = 'two B+B counts differ at main scale on selected centres'
        source = 'REVERSE.md'
    else:
        tau = (start + F(1, 2)) / 2
        if mode == 'strip':
            scope = 'B+B and B+P empty on selected centres, variable strip'
            source = 'GAP.md'
        else:
            scope = 'B+B empty, B+P centrally empty, polynomial growth price'
            source = 'ROUND.md'
    exponent = (1-s)/tau
    assert F(1, 4) < tau < F(1, 2) and (a is None or exponent < a)
    return dict(**common, decision='separated', scope=scope, source=source,
                small_factor_exponent=str(tau), charge_at_most=str(exponent))


def menu(k, delta, p):
    """Equal-weight binary labels. Every row length is divisible by b."""
    p = F(p)
    if min(k, delta) < 1 or not 0 <= p <= 1:
        raise ValueError('positive budgets and a density in [0,1] required')
    b = k * delta + int(k % 2 == 1 or delta % 2 == 0)
    s = int(b*p)
    lower = s * (s-1+2*(b*p-s))/(b*(b-1))
    return dict(block=b, guarantee=str(lower), row_multiple=b,
                source='MENU.md', population=p.denominator)


def hahn(m, d):
    """Return an upper approximation to [k=0] as binomial moment weights."""
    if not 1 <= d < m:
        raise ValueError('require 1 <= d < m')
    c = [F(comb(d, i)*comb(d+i, i), comb(m-1, i)) for i in range(d+1)]
    h = sum(c)
    assert h == F(comb(m+d, d), comb(m-1, d))
    # For a finite domain compute the actual error; for long bands the
    # norm bound in HAHN.md avoids visiting all nodes.
    samples = [sum((-1)**i*c[i]*comb(x, i)
                   for i in range(min(x, d)+1)) for x in range(m)]
    assert sum(x*x for x in samples) == m*h/(2*d+1)
    e = max(map(abs, samples))/h
    if e > 1:
        raise ValueError('select a larger degree for this interval')
    coeff = [F(1)] + [(-1)**i * sum(c[i:]) / (h*(1+2*e))
                      for i in range(1, d+1)]
    assert all(abs(x) <= 1 for x in coeff)
    error = 3*e/(1+2*e)
    for k, val in enumerate(samples, start=1):
        total = sum(w*comb(k, i) for i, w in enumerate(coeff))
        assert total == (val/h+2*e)/(1+2*e) and 0 < total <= error <= 1
    return coeff, error


def empty(m, moments, noise=0):
    """Moments E binom(K,i), i=1..d. Noise is a total absolute error cap."""
    w, bound = hahn(m, len(moments))
    coords = [F(1)] + list(map(F, moments))
    err = F(noise)
    if err < 0:
        raise ValueError('negative error cap')
    total = sum(a*b for a,b in zip(w,coords))
    lower, upper = max(F(0),total-bound-err), min(F(1),total+err)
    return dict(lower=str(lower),upper=str(upper),query=list(map(str,w)),
                inconsistent=lower>upper, source='HAHN.md')


def answer(spec):
    f = {'series': series, 'menu': menu, 'empty': empty}[spec['op']]
    return f(**{k:v for k,v in spec.items() if k!='op'})


def main():
    parser = argparse.ArgumentParser(description=__doc__)
    parser.add_argument('--request', default=str(Path(__file__).with_name('requests.json')))
    args = parser.parse_args()
    cases = json.loads(sys.stdin.read() if args.request=='-' else
                       Path(args.request).read_text())
    print(json.dumps({k:answer(v) for k,v in cases.items()}, ensure_ascii=False,
                     indent=2,sort_keys=True))


if __name__ == '__main__':
    main()
