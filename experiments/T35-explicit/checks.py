"""Independent GP values / zeros and a direct check of the discrete weighted window."""
import math
from pathlib import Path
import subprocess

import numpy as np

from compare import L21, Sample, integer_diagonal, select_layer
from constants import conductor_factors, conductor_sums, log_derivative_transform

root = Path(__file__).resolve().parents[2]
gp_program = """
default(realprecision,30);
{
for(i=1,5,
  d=[3,5,7,15,21][i]; grp=znstar(d,1);
  for(k=1,4, if(gcd(d,k)==1,
    v=0;
    for(a=2,d-1, if(gcd(a,d)==1,
      ch=znconreychar(grp,a);
      if(znconreyconductor(grp,ch)==d,
        v+=exp(-2*Pi*I*chareval(grp,ch,k))*lfun([grp,ch],1,1)/lfun([grp,ch],1))));
    print("M ",d," ",k," ",real(v)))))
}
{
for(i=1,3,
  d=[1,3,5][i]; ks=[1,2,4,11]; v=vector(#ks); if(d>1,grp=znstar(d,1));
  for(a=1,max(d-1,1), if(gcd(a,d)>1,next);
    if(d==1, lf=1, ch=znconreychar(grp,a); if(znconreyconductor(grp,ch)!=d,next); lf=[grp,ch]);
    z=lfunzeros(lf,[-180,180],12);
    for(j=1,#ks,k=ks[j]; twist=if(d==1,1,exp(-2*Pi*I*chareval(grp,ch,k)));
      v[j]+=sqrt(k)*real(twist*sum(t=1,#z,exp(I*z[t]*log(k))/(1/4+z[t]^2)))));
  for(j=1,#ks, print("Z ",d," ",ks[j]," ",v[j])))
}
"""
run = subprocess.run([root/'tools/run-limited.sh', '-m', '1', 'gp', '-fq'],
                     input=gp_program, text=True, capture_output=True, check=True)
if run.stderr:
    raise ArithmeticError(run.stderr)
fac = conductor_factors(150)
ks = [1, 2, 4, 11]
vals, counts = conductor_sums(ks, fac)
merr, zero_err = [], {}
for line in run.stdout.splitlines():
    name, d, k, real = line.split()
    d, k, real = int(d), int(k), float(real)
    if name == 'M':
        merr.append(abs(log_derivative_transform(d, fac[d])[k % d] - real))
    else:
        zero_err[d, k] = vals[d, ks.index(k)]-real
assert len(merr) == 17 and max(merr) < 1.e-10
assert len(zero_err) == 12
print(f'GP direct L derivatives: {len(merr)} comparisons, max difference {max(merr):.3g}')
for d in (1, 3, 5):
    tail = zero_err[d, 1]
    assert 0 < tail < .05
    for k in ks:
        assert abs(zero_err[d, k]) <= math.sqrt(k)*tail + 1.e-11
    print(f'd={d}, exact B minus GP zero sum to 180, k={ks}: ' +
          ' '.join(f'{zero_err[d,k]:+.7f}' for k in ks))
s = np.load(L21/'data/S.npy', mmap_mode='r')
sample = Sample('check', 2, '3|N', {3: 1}, 10000, 10400, 0., None)
discrete = integer_diagonal(s, sample, fac, counts, vals[:, 1])
n = np.arange(sample.lo, sample.hi, 2)
n = n[select_layer(n, sample)]
total = 0.
for x in n:
    weight = math.sqrt(float(s[x//2])*float(s[x]))
    total += weight*sum(vals[d, 1]/counts[d]**2 for d in range(1, math.isqrt(x)+1)
                        if fac[d] is not None and math.gcd(d, x*2) == 1)
error = abs(discrete - 4/math.sqrt(2)*total/len(n))
assert error < 1.e-10
print(f'integer-window inversion vs direct sum: difference {error:.3g}')
