from itertools import combinations, product
from collections import Counter
from math import comb,prod,factorial
import numpy as np, scipy.optimize as opt, scipy.sparse as sp
from sys import argv

def partitions(n, a=1):
 if n==0: yield (); return
 yield (n,)
 for j in range(a, n//2+1):
  for r in partitions(n-j, j): yield (j,)+r

def partw(p): return 1/prod(j**a*factorial(a) for j,a in Counter(p).items())
def subparts(p,b):
 S=[((),0,1)]
 for j,a in Counter(p).items():
  S+=[(s+(j,)*r,t+j*r,w*comb(a,r)) for s,t,w in S for r in range(1,min(a,(b-t)//j)+1)]
 return S
def optimize(n,b,mode='x',cap=4):
 parts=list(partitions(n)); pm={s:i for i,s in enumerate(parts)}
 tests={s:i for i,s in enumerate(s for j in range(b+1) for s in partitions(j))}
 ri=[];ci=[];wt=[]
 for i,p in enumerate(parts):
  for s,t,w in subparts(p,b):
   ri.append(tests[s]);ci.append(i);wt.append(w)
 A=sp.coo_matrix((wt,(ri,ci)),shape=(len(tests),len(parts)),dtype=float).tocsr()
 base=np.array([partw(p)*n for p in parts])
 parity=np.array([(-1)**len(p) for p in parts])
 assert np.max(abs(A@(base*parity)))<1e-6
 obj=np.array([0 if len(p)!=2 else {'x':2*p[0]/n,'unit':1,'xx':4*p[0]*p[1]/n**2,'middle':int(p[0]>=n/6),'chen':int(.1*n<=p[0]<.4*n)}[mode] for p in parts])
 ub=cap*base;ub[0]=0
 ans=opt.linprog(obj,A_eq=A,b_eq=A@base,bounds=np.array([np.zeros_like(base),ub]).T,method='highs',options={'primal_feasibility_tolerance':1e-8})
 if not ans.success:
  print(n,b,mode,ans.message,flush=True)
  return
 co=ans.eqlin.marginals
 print(n,b,mode,ans.fun,obj@base,'ratio',ans.fun/(obj@base),'prefix',np.round([ans.x[pm[p]]/base[pm[p]] for p in sorted(parts) if len(p)==2],3),flush=True)
 print('dual',[(s,round(co[i],4)) for s,i in tests.items() if abs(co[i])>1e-7][:20],flush=True)
if __name__=='__main__':
 for z in argv[1:]:
  n=int(z);optimize(n,n//2)
