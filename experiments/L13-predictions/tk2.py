#!/usr/bin/env python3
"""Gauge test: T_k before/after removing pure terms and after translating x->x+1 (pure terms dropped)."""
import sys
sys.path.insert(0, "../L12-predictions")
from tropical_bound import T
from math import comb
def translate(Q, cx=1, cy=0):
    out=set()
    for (i,j) in Q:
        for a in range(i+1 if cx else 1):
            for b in range(j+1 if cy else 1):
                ii = i-a if cx else i; jj = j-b if cy else j
                out.add((ii,jj))
    return sorted(m for m in out if m[0]>0 and m[1]>0)
def strip(Q): return [m for m in Q if m[0]>0 and m[1]>0]
Qs = {"xy(x+y)":[(2,1),(1,2)], "x^2y^2+xy":[(2,2),(1,1)], "x^3y+xy^3":[(3,1),(1,3)], "x^2y":[(2,1)],
      "x^3+y^3+xy":[(3,0),(0,3),(1,1)], "x^2y^2":[(2,2)], "x^3y^2+x^2y^3":[(3,2),(2,3)], "x^2+y^2+xy":[(2,0),(0,2),(1,1)]}
for n,Q in Qs.items():
    print(n); print("   raw      ", T(Q,8,A=10)); print("   stripped ", T(strip(Q),8,A=10))
    print("   x->x+1   ", translate(strip(Q),1,0), T(translate(strip(Q),1,0),8,A=10))
    print("   both+1   ", T(translate(strip(Q),1,1),8,A=10))
