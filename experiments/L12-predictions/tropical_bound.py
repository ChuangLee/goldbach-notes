#!/usr/bin/env python3
"""P5: predicted pi-adic valuation of k x k minors of (zeta^{Q(r,s)}) for a polynomial phase Q(x,y).
cost(i,j) = least a>=0 with x^i y^j in supp(Q^a)  (a=0: only (0,0)).
T_k(Q) = min cost of a k-matching between x-degrees and y-degrees (Cauchy-Binet + tropical assignment)."""
import sys, numpy as np
from scipy.optimize import linear_sum_assignment
def supp_powers(Q, A):
    out = {(0,0):0}; cur = {(0,0)}
    for a in range(1, A+1):
        cur = {(i+u, j+v) for (i,j) in cur for (u,v) in Q}
        for m in cur: out.setdefault(m, a)
    return out
def T(Q, kmax, A=8):
    c = supp_powers(Q, A); D = max(max(i,j) for i,j in c)+1; BIG = 10**6
    res = []
    for k in range(1, kmax+1):
        n = 2*D-k; C = np.full((n,n), BIG, dtype=float)
        for (i,j),a in c.items(): C[i,j] = a
        C[:D, D:] = 0; C[D:, :D] = 0
        r, cc = linear_sum_assignment(C); res.append(int(C[r,cc].sum()))
    return res
if __name__ == "__main__":
    Qs = {"xy":[(1,1)], "xy(x+y)":[(2,1),(1,2)], "x^2y+xy^2+xy":[(2,1),(1,2),(1,1)], "x^2y^2+xy":[(2,2),(1,1)], "x^2y":[(2,1)], "x^3y+xy^3":[(3,1),(1,3)]}
    for name,Q in Qs.items(): print(name, T(Q, 8))
