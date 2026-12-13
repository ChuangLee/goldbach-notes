# [A] 用线性规划复核 G12/G13 的常数：min c0 s.t. 非负系数、两项约束
import numpy as np
from scipy.optimize import linprog
from fractions import Fraction as Fr
K=80; k=np.arange(K+1)
def mn(d1,tau,t=2/3):
    c=np.zeros(K+1); c[0]=1
    A=[k-(1+d1)]                                    # M<=(1+d1)F
    g=k*(k-1)*t**np.maximum(k-2,0)-tau*k*t**np.maximum(k-1,0)
    A.append(-g)                                    # F''(t)>=tau F'(t)
    r=linprog(c,A_ub=np.array(A),b_ub=[0,0],A_eq=[np.ones(K+1)],b_eq=[1],bounds=(0,None))
    return r.fun,[(int(i),round(float(x),5)) for i,x in enumerate(r.x) if x>1e-9]
print("G12 (1/3,5/6):",mn(1/3,5/6),"23/291=",23/291)
print("G13 (1/3,2/3):",mn(1/3,2/3),"1/69=",1/69)
ds=(313**.5-17)/2
print("G13 临界 δ*=",ds,mn(ds,1-ds))
print("G03 (1/3, 对 M: F''(2/3)>M/2) 另行")
