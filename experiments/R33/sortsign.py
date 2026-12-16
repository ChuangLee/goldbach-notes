"""R33 machine screen of sort witnesses. For any f: [n] -> integers, the stable sort by f is a
permutation of [n]; its sign is (-1)^Inv(f(0..n-1)). Screen a grammar of f against lambda(n)
on rough squarefree n, inside each class n mod 8, all n and composite n separately."""
import sys, json, numpy as np
A,B=int(sys.argv[1]),int(sys.argv[2])
spf=np.zeros(B+1,dtype=np.int64)
for i in range(2,B+1):
    if spf[i]==0: spf[i::i][spf[i::i]==0]=i
def fac(n):
    f=[]
    while n>1: f.append(int(spf[n])); n//=int(spf[n])
    return f
def sgn_sort(v):
    perm=np.argsort(v,kind='stable'); n=len(perm); seen=np.zeros(n,dtype=bool); c=0; perm=perm.tolist()
    for i in range(n):
        if not seen[i]:
            c+=1; j=i
            while not seen[j]: seen[j]=True; j=perm[j]
    return 1 if (n-c)%2==0 else -1
def powmod(x,e,n):
    r=np.ones_like(x); b=x%n
    while e:
        if e&1: r=r*b%n
        b=b*b%n; e>>=1
    return r
def seqs(n):
    x=np.arange(n,dtype=np.int64); d={}
    for k in (2,3,4,5,6,7): d[f'x^{k}']=powmod(x,k,n)
    d['x^n']=powmod(x,n,n)
    d['x^(n-2)']=powmod(x,n-2,n)
    d['x(x+1)/2']=(x*(x+1)//2)%n
    d['x^2+1']=(x*x+1)%n
    d['x^3+x']=(x*x%n*x+x)%n
    d['2x^2']=(2*x*x)%n
    for g in (2,3):
        v=np.ones(n,dtype=np.int64)
        for i in range(1,n): v[i]=v[i-1]*g%n
        d[f'{g}^x']=v
    v=np.ones(n,dtype=np.int64)
    for i in range(1,n): v[i]=v[i-1]*i%n
    d['x!']=v
    d['floor(x^2/n)']=x*x//n
    d['floor(x^3/n) mod n']=(x*x%n*x)//n
    d['x^2 mod n, floor']=(x*x%n)*2//n
    d['3x']=3*x%n
    return d
rows=[]; names=None
for n in range(A|1,B,2):
    f=fac(n)
    if f[0]<11 or len(set(f))<len(f): continue
    d=seqs(n)
    if names is None: names=list(d)
    rows.append([n,len(f)]+[sgn_sort(d[k]) for k in names])
R=np.array(rows); n=R[:,0]; om=R[:,1]; lam=(-1.0)**om
def z(a,b):
    if len(a)<30: return 0.0
    a=a-a.mean(); b=b-b.mean(); s=a.std()*b.std()
    return 0.0 if s==0 else round(float((a*b).mean()/s*np.sqrt(len(a))),2)
out={'rows':len(R),'Omega':{int(k):int((om==k).sum()) for k in np.unique(om)},'z':{}}
for i,k in enumerate(names):
    f=R[:,2+i].astype(float); comp=om>=2
    out['z'][k]={'all_by_mod8':[z(f[n%8==c],lam[n%8==c]) for c in (1,3,5,7)],
                 'composite_by_mod8':[z(f[comp&(n%8==c)],lam[comp&(n%8==c)]) for c in (1,3,5,7)],
                 'mean':round(float(f.mean()),3)}
print(json.dumps(out,indent=0))
