import numpy as np
import scipy.sparse as sp
from scipy.optimize import linprog
from math import log
def optimize(n):
 weights=[];idx=[]; x=(np.arange(n)+.5)/n*.5
 for i in range(n):
  for j in range(i,n):
   for k in [2*n-1-i-j,2*n-2-i-j]:
    if k<j or k>=n:continue
    mult=6 if i<j<k else (3 if i<k else 1);idx.append((i,j,k));weights.append(mult/(48*n*n*x[i]*x[j]*x[k]))
 m=len(weights)
 A=sp.coo_matrix((np.ones(3*m),(np.arange(3*m)//3,np.ravel(idx))),shape=(m,n)).tocsr()
 obj=np.r_[1/(2*n*x*(1-x)),weights]
 con=sp.bmat([[A,-sp.eye(m)],[-A,-sp.eye(m)]])
 r=linprog(obj,A_ub=con,b_ub=np.r_[np.ones(m),-np.ones(m)],method='highs')
 print(n,r.success,2*r.fun)
 print(' '.join(f'{a:.4g}' for a in r.x[:n]))
if __name__=='__main__':
 import sys
 for n in sys.argv[1:]:optimize(int(n))
