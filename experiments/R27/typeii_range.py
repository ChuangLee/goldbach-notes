import sys,json,time
sys.path.insert(0,'x/rev')
from judge import *
N=int(sys.argv[1]);t0=time.time()
R=Rows(N,prime_x=True)
for f in (['T1:0.5'],['T1:0.5','DIV:0.45:0.5'],['T1:0.5','DIV:0.4:0.5'],['T1:0.5','DIV:0.35:0.5'],['T1:0.5','DIV:0.3:0.5'],['T1:0.5','DIV:0.25:0.34']):
    r=judge(N,f,prime_x=True,R=R)
    print(N,f,r['rows'],r['readings'],r['G'],r['lp_min'],r['lp_max'],round(time.time()-t0),flush=True)
