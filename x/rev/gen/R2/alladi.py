# x/rev/gen/R2/alladi.py -- lambda-Buchstab table.  RUN: tools/run-limited.sh -m 1 python3 x/rev/gen/R2/alladi.py   (arrays 4 x 12000 float64, < 1 MB)
# units: counts of N^(1/u)-rough elements = X/log z * (.)    omega: (u w)'=w(u-1), w=1/u on [1,2]   (Buchstab; cited)
#        m: (u m)'=-m(u-1), m=-1/u on [1,2]   (lambda-sifted sum; Alladi 1982; cited)      F,f: linear sieve functions (Jurkat-Richert; cited)
# derived [d]: P = O - Codd, O >= f(s)/2 * e^-g, E <= F(s)/2 * e^-g with s = u*theta2 (linear sieve on the classes lambda=+-1 given twisted Type I at level theta2);
#   Codd <= b*M  =>  P>0 if F(s)/f(s) < (1-b)/b.   theta2*(u,b) = s*(b)/u.
import numpy as np, json, math, os
h = 0.001; U = 12.0; n = int(round((U - 1) / h)) + 1; u = 1 + h * np.arange(n); k1 = int(round(1 / h)); eg = math.exp(0.5772156649015329)
def dde(sign):
    y = np.zeros(n); y[:k1 + 1] = sign / u[:k1 + 1]
    for i in range(k1, n - 1):
        y[i + 1] = (u[i] * y[i] + sign * h * 0.5 * (y[i - k1] + y[i + 1 - k1])) / u[i + 1]
    return y
w = dde(1.0)
m = np.zeros(n); m[:k1 + 1] = -1 / u[:k1 + 1]
for i in range(k1, n - 1): m[i + 1] = (u[i] * m[i] - h * 0.5 * (m[i - k1] + m[i + 1 - k1])) / u[i + 1]
# linear sieve F,f on s grid (same grid, s=u): F=2e^g/s (s<=3), f=2e^g ln(s-1)/s (2<=s<=4), (sF)'=f(s-1), (sf)'=F(s-1)
F = np.zeros(n); f = np.zeros(n); F[:] = 2 * eg / u
for i in range(n):
    if u[i] >= 2: f[i] = 2 * eg * math.log(max(u[i] - 1, 1)) / u[i]
i3 = int(round(2 / h)); 
for i in range(i3, n - 1):
    F[i + 1] = (u[i] * F[i] + h * 0.5 * (f[i - k1] + f[i + 1 - k1])) / u[i + 1]
for i in range(k1, n - 1):
    if u[i] >= 2: f[i + 1] = (u[i] * f[i] + h * 0.5 * (F[i - k1] + F[i + 1 - k1])) / u[i + 1]
ratio = np.where(f > 1e-12, F / np.maximum(f, 1e-12), np.inf)
def sstar(b):
    t = (1 - b) / b; j = np.nonzero(ratio < t)[0]; return float(u[j[0]]) if len(j) and b < 0.5 else None
zc = [float(u[i]) for i in range(k1, n - 1) if m[i] * m[i + 1] < 0]
rows = []
for uu in (2.5, 3, 3.5, 4, 4.25, 4.5, 5, 5.5, 6, 7, 8, 10, 12):
    i = int(round((uu - 1) / h)); P = 1 / uu; od = (w[i] - m[i]) / 2; b0 = (od - P) / w[i]; s0 = sstar(b0) if b0 > 1e-9 else 2.0; s2 = sstar(2 * b0) if b0 > 1e-9 else 2.0
    rows.append(dict(u=uu, omega=round(float(w[i]), 5), m=round(float(m[i]), 5), L_over_M=round(float(m[i] / w[i]), 5), P_over_M=round(P / w[i], 5), oddcomp_over_M=round(float(b0), 5),
                     slack_2P_over_M=round(2 * P / w[i], 5), th2_b0=round(s0 / uu, 4) if s0 else None, th2_2b0=round(s2 / uu, 4) if s2 else None))
best = min(((sstar(2 * ((w[i] - m[i]) / 2 - 1 / u[i]) / w[i]) or 99) / u[i], float(u[i])) for i in range(int(3.05 / h) - k1 * 0 - 1000 + 1000, n, 50) if 0 < ((w[i] - m[i]) / 2 - 1 / u[i]) / w[i] < 0.25)
out = dict(zeros_of_m=[round(z, 3) for z in zc], rows=rows, best_th2_parity_limited=[round(best[0], 4), round(best[1], 3)], g="d")
json.dump(out, open(os.path.dirname(os.path.abspath(__file__)) + "/alladi.json", "w")); print(json.dumps(out, indent=0))
