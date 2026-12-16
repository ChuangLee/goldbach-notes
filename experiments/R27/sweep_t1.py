import sys,json
sys.path.insert(0,'x/rev')
from judge import *
out=[]
for N in (50000,200000,800000):
    R=Rows(N)
    for t in (0.5,0.55,0.6,0.7,0.85,1.0):
        for tol in (0,0.5,1.0):
            if N==800000 and t>0.85: continue
            r=judge(N,[f'T1:{t}'],tol=tol,R=R)
            print(N,t,tol,r['rows'],r['readings'],r['G'],r['lp_min'],r['lp_max'],r['W']['chi2'],flush=True)
