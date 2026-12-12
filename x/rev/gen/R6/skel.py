# x/rev/gen/R6/skel.py -- reverse question on the ledger law: other exact pointwise skeletons 1_P(m) = sum_i a_i f_i(m) on odd m in (sqrt X, X),
#   f_i in the statistic dictionary; summing over m=N-p gives P(N) = sum_i a_i F_i(N).  cost 0 = theorem-controlled atom, cost>0 = open atom.
#   min sum cost_i |a_i|  (basis pursuit) under schemes that forbid atom families; support -> exact rational check (integer arithmetic).
# atoms: I_d=1[d|m]; T_d=lam(m/d)1[d|m]; U_d=mu(m/d)1[d|m]; Om_k=1[Omega=k] (k>=2); om_k=1[omega=k] (k>=2); tau, mu^2, 2^omega (Titchmarsh class); tau_3;
#        t4_j=1[tau=j mod 4]; r2/4=1*chi_4, r8=1*chi_8, r3=1*chi_3; classes m mod 8, mod 3; rough u in 3,4,5: M_u=1[P^->X^(1/u)], L_u=lam*M_u, W_(k,u)=1[Omega=k]*M_u (k>=2); Fz_j=1[omega_z(m)=j], z=X^(1/4)
# RUN: tools/run-limited.sh -m 2 python3 x/rev/gen/R6/skel.py X        (X=4096: A 1984 x ~6400 dense, < 0.4 GB)
import sys, os, json, math, numpy as np
from fractions import Fraction
from scipy.optimize import linprog
import scipy.sparse as sp
H = os.path.dirname(os.path.abspath(__file__)); X = int(sys.argv[1]) if len(sys.argv) > 1 else 4096
mf = np.zeros(X + 1, np.int64); Om = np.zeros(X + 1, np.int64); om = np.zeros(X + 1, np.int64)
for i in range(2, X + 1):
    if mf[i] == 0:
        v = mf[i::i]; v[v == 0] = i; om[i::i] += 1; q = i
        while q <= X: Om[q::q] += 1; q *= i
lam = 1 - 2 * (Om & 1); mu = np.where(Om == om, lam, 0); tau = np.zeros(X + 1, np.int64)
for d in range(1, X + 1): tau[d::d] += 1
n = np.arange(X + 1); isp = (mf == n) & (n > 1); mfx = mf.copy(); mfx[:2] = X + 1
chi4 = np.array([0, 1, 0, -1])[n % 4]; chi8 = np.array([0, 1, 0, 1, 0, -1, 0, -1])[n % 8]; chi3 = np.array([0, 1, -1])[n % 3]
def dconv(f, g=None):
    r = np.zeros(X + 1, np.int64)
    for d in range(1, X + 1):
        if f[d]: r[d::d] += f[d] * (1 if g is None else g[1:X // d + 1])
    return r
r4 = dconv(chi4); r8 = dconv(chi8); r3_ = dconv(chi3); tau3 = dconv(tau)
sq = int(X ** .5); m = np.arange(sq | 1, X, 2); m = m[m > sq]; b = isp[m].astype(np.int64)
A = []; nm = []; cls = []; cost = []
def add(name, f, c, k):
    if np.any(f): A.append(f.astype(np.int64)); nm.append(name); cost.append(c); cls.append(k)
for d in range(1, X, 2): add("I%d" % d, (m % d == 0), 0.0 if d <= sq else 1.0, "I<=" if d <= sq else "I>")
for d in range(1, X, 2):
    k = m % d == 0; f = np.zeros(len(m), np.int64); f[k] = lam[m[k] // d]; add("T%d" % d, f, 1.0, "T")
for d in range(1, X, 2):
    k = m % d == 0; f = np.zeros(len(m), np.int64); f[k] = mu[m[k] // d]; add("U%d" % d, f, 1.0, "U")
for k in range(2, 13): add("Om%d" % k, Om[m] == k, 1.0, "Om")
for k in range(2, 6): add("om%d" % k, om[m] == k, 1.0, "om")
add("tau", tau[m], 0.0, "thm"); add("musq", mu[m] ** 2, 0.0, "thm"); add("2^om", 2 ** om[m], 0.0, "thm"); add("tau3", tau3[m], 1.0, "tau3")
for j in range(4): add("t4_%d" % j, tau[m] % 4 == j, 1.0, "t4")
add("r2/4", r4[m], 1.0, "rho"); add("r8", r8[m], 1.0, "rho"); add("r3", r3_[m], 1.0, "rho")
for a in (1, 3, 5, 7): add("m%d(8)" % a, m % 8 == a, 0.0, "thm")
for a in (1, 2): add("m%d(3)" % a, m % 3 == a, 0.0, "thm")
for u in (3, 4, 5):
    S = mfx[m] ** u > X; add("M_%d" % u, S, 0.5, "M_S"); add("L_%d" % u, lam[m] * S, 1.0, "L_S")
    for k in range(2, u + 1): add("W%d_%d" % (k, u), (Om[m] == k) & S, 1.0, "W_S")
z = int(X ** .25); pz = [p for p in range(3, z + 1) if isp[p]]; oz = sum((m % p == 0).astype(int) for p in pz)
for j in range(0, len(pz) + 1): add("Fz%d" % j, oz == j, 0.25, "Fz")
A = np.array(A).T; cost = np.array(cost); cls = np.array(cls); K = A.shape[1]; print("m", len(m), "atoms", K, flush=True)
def solve(forbid=(), over=None, tag=""):
    c = cost.copy()
    if over:
        for k, v in over.items(): c[cls == k] = v
    ok = np.array([k not in forbid for k in cls]); idx = np.nonzero(ok)[0]; As = sp.csr_matrix(A[:, idx].astype(float))
    r = linprog(np.r_[c[idx], c[idx]] + 1e-6, A_eq=sp.hstack([As, -As]).tocsr(), b_eq=b.astype(float), bounds=(0, None), method="highs")
    if r.status != 0: return dict(tag=tag, forbid=list(forbid), feasible=False)
    a = r.x[:len(idx)] - r.x[len(idx):]; s = np.nonzero(np.abs(a) > 1e-7)[0]
    fr = [Fraction(float(a[i])).limit_denominator(720) for i in s]; Dn = 1
    for f in fr: Dn = Dn * f.denominator // math.gcd(Dn, f.denominator)
    exact = False
    if Dn < 10 ** 9: lhs = sum(int(f * Dn) * A[:, idx[i]] for f, i in zip(fr, s)); exact = bool(np.array_equal(lhs, Dn * b))
    by = {}
    for f, i in zip(fr, s):
        k = cls[idx[i]]; e = by.setdefault(k, [0, 0.0, []]); e[0] += 1; e[1] += abs(float(f)) * c[idx[i]]; e[2].append([nm[idx[i]], str(f)])
    return dict(tag=tag, forbid=list(forbid), feasible=True, cost=round(float((np.abs(a) * c[idx]).sum()), 4), support=len(s), open_atoms=int(sum(1 for i in s if c[idx[i]] > 0)), exact=exact, denom=Dn,
                by_class={k: [v[0], round(v[1], 4), sorted(v[2], key=lambda t: -abs(Fraction(t[1])))[:14]] for k, v in by.items()})
out = []
def emit(d): d = dict(X=X, **d); out.append(d); print(json.dumps(d), flush=True)
# ledger law itself as a row of the dictionary (cost under the same prices)
odd = [k for k in range(3, 13, 2) if (Om[m] == k).any()]; emit(dict(tag="ledger", cost=0.5 + len(odd), open_atoms=1 + len(odd), atoms=["T1"] + ["Om%d" % k for k in odd]))
SCH = [("S1 all atoms", ()), ("S2 no Liouville/Moebius twists", ("T", "U", "L_S")), ("S3 no layers", ("Om", "om", "W_S", "t4", "Fz")), ("S4 no twists, no layers", ("T", "U", "L_S", "Om", "om", "W_S", "t4", "Fz")),
       ("S5 only I, U", ("T", "L_S", "Om", "om", "W_S", "t4", "Fz", "rho", "tau3", "M_S")), ("S6 only I<=, T", ("I>", "U", "L_S", "Om", "om", "W_S", "t4", "Fz", "rho", "tau3", "M_S")),
       ("S7 no rough atoms", ("M_S", "L_S", "W_S", "Fz")), ("S8 no rough, no global layers", ("M_S", "L_S", "W_S", "Fz", "Om", "om", "t4")), ("S9 no rough, no layers, no T1-only: twists d>1 only", ("M_S", "L_S", "W_S", "Fz", "Om", "om", "t4"))]
if len(sys.argv) > 2 and sys.argv[2] == "rho":      # r2, r8, r3 as theorem atoms (sum_p r(N-p): Hooley / Linnik): do they open a skeleton without rough atoms
    for tag, fb in SCH[:1] + SCH[3:4] + SCH[6:8]: emit(solve(fb, over={"rho": 0.0}, tag=tag + " | rho free"))
    open(H + "/skel.jsonl", "a").write("".join(json.dumps(r) + "\n" for r in out)); sys.exit()
for tag, fb in SCH:
    emit(solve(fb, tag=tag))
# family pricing: a whole T family below X^th counts as one leaf (cost th-independent small), I> stays unit
for th in (0.2, 0.3, 0.4, 0.5):
    c0 = cost.copy(); D = X ** th
    for i, (k, nme) in enumerate(zip(cls, nm)):
        if k == "T": cost[i] = 0.01 if int(nme[1:]) <= D else 1.0
    emit(dict(th2=th, **solve(("M_S", "L_S", "W_S", "Fz", "U"), tag="T<=X^th at .01, global layers unit, no rough"))); emit(dict(th2=th, **solve(("M_S", "L_S", "W_S", "Fz", "U", "Om", "om", "t4"), tag="T<=X^th at .01, no layers")))
    cost[:] = c0
open(H + "/skel.jsonl", "a").write("".join(json.dumps(r) + "\n" for r in out))
