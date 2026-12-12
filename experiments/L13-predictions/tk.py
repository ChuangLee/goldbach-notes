#!/usr/bin/env python3
"""T_k(Q) for a list of phases (same definition as L12 tropical_bound.py); prints gp-readable vectors."""
import sys
sys.path.insert(0, "../L12-predictions")
from tropical_bound import T
Qs = {
 "xy":[(1,1)], "xy(x+y)":[(2,1),(1,2)], "x^2y^2+xy":[(2,2),(1,1)], "x^3y+xy^3":[(3,1),(1,3)],
 "x^2y":[(2,1)], "x^2+y^2":[(2,0),(0,2)], "(x+y)^2":[(2,0),(1,1),(0,2)], "x+y+xy":[(1,0),(0,1),(1,1)],
 "x^2+xy":[(2,0),(1,1)], "x^3+y^3+xy":[(3,0),(0,3),(1,1)], "x^2y+y^2":[(2,1),(0,2)], "x^2y+xy^2+xy":[(2,1),(1,2),(1,1)],
 "x^3y^2+x^2y^3":[(3,2),(2,3)], "x^2y^2":[(2,2)], "x^2y+x":[(2,1),(1,0)], "(x+y)^3":[(3,0),(2,1),(1,2),(0,3)],
 "x^3+xy":[(3,0),(1,1)], "x^2y^2+x^2y+xy^2":[(2,2),(2,1),(1,2)],
}
for n,Q in Qs.items(): print(n, T(Q, 8, A=10))
