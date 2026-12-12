# L22: window trend for the divisor problem (finite-x correction check). RUN: tools/run-limited.sh -m 2 python3 experiments/L22-spectrum/lat2.py
import numpy as np
A=np.memmap("experiments/L22-spectrum/data/D.f32",dtype=np.float32,mode="r")
print("# divisor: window, var (limit 0.9814), f(2) (pred .8786), f(3) (pred .7358)")
for X0,X1 in ((1e5,2e5),(1e6,2e6),(4e6,8e6),(1e7,2e7)):
    X0=int(X0);X1=int(X1); x=np.arange(X0,X1,dtype=np.float64)
    a=A[X0:X1].astype(np.float64)/x**0.25; a-=a.mean(); out=[a.var()]
    for k in (2,3):
        b=A[k*X0:k*X1:k].astype(np.float64)/(k*x)**0.25; b-=b.mean(); out.append((a*b).mean()/a.var())
    print("[%g,%g)  %.4f  %.4f  %.4f"%(X0,X1,*out))
