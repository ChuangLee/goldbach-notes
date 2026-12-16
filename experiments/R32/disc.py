import sys,json,numpy as np
d=np.loadtxt(sys.argv[1]); n,om,m4=d[:,0],d[:,1],d[:,2]; F=d[:,3:]
K=[3,7,11,19,23,43,5,13,101,103]; lam=(-1)**om; chi=np.where(m4==1,1,-1); rng=np.random.default_rng(1)
def z(a,b):
    a=a-a.mean(); b=b-b.mean(); s=a.std()*b.std()
    return 0.0 if s==0 else float((a*b).mean()/s*np.sqrt(len(a)))
out={'rows':len(n),'z':{}}; allz=[]; null=[]
for i,k in enumerate(K):
    for j,name in enumerate(('disc_std','disc_bal','mu_poly')):
        f=F[:,3*i+j]
        for tn,t in (('lam',lam),('lam_chi4',lam*chi)):
            v=round(z(f,t),2); out['z'][f'k{k}_{name}_{tn}']=v; allz.append(abs(v))
            null.append(abs(z(f,rng.permutation(t))))
        # consistency: disc sign vs mu of the digit polynomial mod k (Pellet inside F_k[T])
        if j==0: out['z'][f'k{k}_pellet_check']=round(float(np.mean(F[:,3*i]==F[:,3*i+2])),3)
out['max_abs_z']=max(allz); out['null_max']=round(max(null),2); out['tests']=len(allz)
print(json.dumps(out,indent=0))
