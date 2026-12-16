from math import prod,factorial
import numpy as np
import scipy.sparse as sp
from scipy.optimize import linprog
from itertools import combinations
from collections import Counter
import sys
def partitions(n,k,u=1):
    if k==1:
        if n>=u: yield (n,)
        return
    for j in range(u,n//k+1):
        for z in partitions(n-j,k-1,j):yield (j,*z)
def solve(B,theta,positive4=0,save=False):
    cut=int(B*theta)
    js=[(i,j) for i in range(1,1+cut//2) for j in range(i,1+cut-i)]
    keys={e:i for i,e in enumerate(js)}
    mat=[];y=[];w=[];rows=[]
    for k in [3,4]:
        for t in partitions(B,k):
            if k==4 and B-t[-1]<=cut:continue
            for q in combinations(t,2):
                if q in keys:mat.append((len(y),keys[q]))
            rows.append(t)
            y.append((k==3 and 2*t[-1]<B)+0.)
            v=B/prod(t)/prod(factorial(j) for j in Counter(t).values())
            w.append(v*(1 if k==3 else 1-positive4))
    i,j=zip(*mat)
    M=sp.csr_matrix((np.ones(len(i)),(i,j)),shape=(len(y),len(js)))
    c=M.T@np.array(w)
    ans=linprog(-c,A_ub=M,b_ub=np.array(y),bounds=(None,None),method='highs')
    print(B,cut,theta,*M.shape,'raw',np.dot(y,w),'best',-ans.fun if ans.success else str(ans.message),'unseen',np.dot(y,w)+ans.fun if ans.success else 0,flush=True)
    if save and ans.success:
        np.savez('lp%dx%d.npz'%(B,cut),B=B,cut=cut,x=ans.x,edges=js,y=y,w=w,m=M@ans.x)
    return ans
if __name__=='__main__':
 for B in map(int,sys.argv[1:]):
  for theta in (6/11,5/9,.58,.6,.62,.63,2/3):
    solve(B,theta)
