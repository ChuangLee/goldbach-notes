"""M57 transfer. A fixed bounded observable on the ordered factors, and its reference."""
from argparse import ArgumentParser
from decimal import Decimal as D, localcontext, ROUND_CEILING
from fractions import Fraction as Q
import json
from math import exp, factorial
from pathlib import Path
from random import Random

from rank import coefficients, decimal, rate


def parameters():
    checks = []
    for inv, sigma, beta in [(512,Q(1,2**20),Q(3,5)),(16,Q(1,256),Q(1,2)),(4,Q(1,14),Q(27,100))]:
        s = Q(1,inv)
        lo, hi = rate(s, 16)
        gap = s*s*(1+2*s)/(1+s)
        eps = (gap-sigma)/4
        margins = dict(
            circle=lo-beta,
            phase=1-2*sigma-4*eps-eps*eps,
            cost=gap-sigma-eps*(1+1/(1+s)),
            average=Q(1,4)-sigma)
        assert all(m>0 for m in margins.values())
        checks.append(dict(s=str(s), sigma=str(sigma), beta=str(beta), delta=str(gap),
                           eps=str(eps), beta_interval=[str(lo),str(hi)],
                           margins={k:str(v) for k,v in margins.items()}))
    return checks


def exceeds(q, b, N):
    """Test q**b > N without expanding powers at the very large absolute cutoff."""
    return b >= N.bit_length() or q**b > N


class Probe:
    def __init__(self, h, inv=512, precision=64):
        if h < 1024 or inv < 4 or precision < 24:
            raise ValueError('need h>=1024, inverse_s>=4, precision>=24')
        self.h, self.inv, self.U = h, inv, 1 << (h//1024)
        self.precision = precision
        with localcontext() as ctx:
            ctx.prec = precision
            self.X = D(2).ln()*(h//1024)
            self.M = int((256*self.X).to_integral_value(rounding=ROUND_CEILING))
            lo,hi = rate(Q(1,inv),2*precision)
            beta = decimal((lo+hi)/2)
            scale = (-beta*self.X).exp()/D(self.M).sqrt()
            # j=0 is deliberately absent. A rank j uses slot j in the prefix.
            self.prefix = [D(0)]
            for _, response in coefficients(self.X, D(1)/inv, self.M-2, D(1)):
                self.prefix.append(self.prefix[-1]+response*scale)
            self.l1 = sum(abs(v-u) for u,v in zip(self.prefix,self.prefix[1:]))
            assert self.l1 <= 1

    def between(self, left, right):
        """Counts of coordinates <= 1/(2h) and <= 1/h. O(1) per row."""
        with localcontext() as ctx:
            ctx.prec = self.precision
            return self.prefix[max(0,right-1)]-self.prefix[max(0,left-1)]

    def integral_row(self, N, primes):
        """Caller supplies the distinct prime factors of a squarefree complement."""
        k = len(primes)
        if k<3 or k>self.M or len(set(primes)) != k:
            return D(0)
        if min(primes)<2 or N<4:
            raise ValueError('invalid integer row')
        if not exceeds(min(primes),self.U,N):
            return D(0)
        return self.between(sum(not exceeds(q,2*self.h,N) for q in primes),
                            sum(not exceeds(q,self.h,N) for q in primes))

    def row(self, t):
        if not (3 <= len(t) <= self.M) or min(t)*self.U <= 1:
            return D(0)
        return self.between(sum(2*self.h*x<=1 for x in t),sum(self.h*x<=1 for x in t))

    def reference(self, k, samples, seed):
        """Sample the ordinary layer integral. Output is numerical, not a prime-row bound."""
        if not (3<=k<=self.M) or samples < 1:
            raise ValueError('need a read layer and a positive sample size')
        rng = Random(seed)
        X = float(self.X)
        nonzero = 0
        total = D(0)
        for _ in range(samples):
            t = [exp(-X*rng.random()) for _ in range(k-1)]
            y = self.row(t+[1-sum(t)])
            nonzero += int(y != 0)
            total += y
        return dict(k=k, seed=seed, samples=samples, nonzero=nonzero,
                    estimated_integral=format(total*self.X**(k-1)/factorial(k-1)/samples,'.12E'))

    def describe(self):
        return dict(h=self.h, log2_U=self.h//1024, M=self.M, inverse_s=self.inv,
                    l1=format(self.l1,'.14E'), first_weights=[format(v-u,'.12E')
                    for u,v in zip(self.prefix[:10],self.prefix[1:11])])


def report():
    runs = []
    for h in (16384,32768,65536):
        obj = Probe(h)
        runs.append(dict(probe=obj.describe(), reference=obj.reference(round(float(obj.X)),4096,57+h)))
    return dict(checks=parameters(), runs=runs)


if __name__ == '__main__':
    cli = ArgumentParser(description=__doc__)
    cli.add_argument('--h',type=int)
    cli.add_argument('--inv',type=int,default=512)
    args = cli.parse_args()
    if args.h is not None:
        p = Probe(args.h,args.inv)
        print(json.dumps(dict(p.describe(),prefix=list(map(str,p.prefix)))))
    else:
        path = Path(__file__).with_name('probe.json')
        path.write_text(json.dumps(report(),indent=2)+'\n')
        print(path.name)
