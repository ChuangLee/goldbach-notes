"""R35 high bits vs low bit. Inv_k(n) = inversion number of (i^k mod n), an integer of size n^2/4.
Low bit = lambda(n) chi_-4(n) on the bijective domain (R31). Questions:
 (a) does the SIZE  F = (Inv - n(n-1)/4)/n^1.5  correlate with lambda on rough n?  (fuzzy high-low law)
 (b) are bits 1,2 of Inv functions of (n mod 16, omega, lambda)?  (bet 279a8c)
Rows are cached to inv_rows.json."""
import sys, json, math, numpy as np
A,B,LP=int(sys.argv[1]),int(sys.argv[2]),int(sys.argv[3])
KS=(3,7,11,19)
spf=np.zeros(B+1,dtype=np.int64)
for i in range(2,B+1):
    if spf[i]==0: spf[i::i][spf[i::i]==0]=i
def fac(n):
    f=[]
    while n>1: f.append(int(spf[n])); n//=int(spf[n])
    return f
def inv_count(v):
    Bk=512; tot=0; prev=np.empty(0,dtype=np.int64)
    for s in range(0,len(v),Bk):
        b=v[s:s+Bk]
        tot+=int((len(prev)-np.searchsorted(prev,b,side='right')).sum())
        tot+=int(np.triu(b[:,None]>b[None,:],1).sum())
        prev=np.sort(np.concatenate([prev,b]))
    return tot
def powmod(x,e,m):
    r=np.ones_like(x); b=x%m
    while e:
        if e&1: r=r*b%m
        b=b*b%m; e>>=1
    return r
rows=[]
for n in range(A|1,B,2):
    f=fac(n)
    if f[0]<LP or len(set(f))<len(f): continue
    x=np.arange(n,dtype=np.int64); ph=math.prod(p-1 for p in f)
    r=[n,len(f)]
    for k in KS+(n,):
        r.append(inv_count(powmod(x,k,n)) if math.gcd(k,ph)==1 else -1)
    rows.append(r)
json.dump(rows,open('experiments/R35/inv_rows.json','w'))
R=np.array(rows,dtype=np.int64); n=R[:,0]; om=R[:,1]; lam=(-1.0)**om; chi=np.where(n%4==1,1.0,-1.0)
def z(a,b):
    if len(a)<50: return None
    a=a-a.mean(); b=b-b.mean(); s=a.std()*b.std()
    return None if s==0 else round(float((a*b).mean()/s*math.sqrt(len(a))),2)
out={'rows':len(R),'Omega':{int(k):int((om==k).sum()) for k in np.unique(om)},'k':{}}
for j,k in enumerate(list(KS)+['n']):
    I=R[:,2+j]; m=I>=0; d={'domain':int(m.sum())}
    nn=n[m].astype(float); F=(I[m]-nn*(nn-1)/4)/nn**1.5
    b0=(I[m]&1); pred=((1-lam[m]*chi[m])//2).astype(np.int64)
    if k=='n': pred=np.where(n[m]%4==3,pred,0)
    d['low_bit_law_exceptions']=int((b0!=pred).sum())
    d['F_std']=round(float(F.std()),4); d['F_mean']=round(float(F.mean()),4)
    d['z(F,lambda)']=z(F,lam[m]); d['z(F,lambda*chi)']=z(F,lam[m]*chi[m]); d['z(|F|,lambda)']=z(np.abs(F),lam[m]); d['z(F^2,omega)']=z(F*F,om[m].astype(float))
    comp=om[m]>=2
    d['composite: z(F,lambda)']=z(F[comp],lam[m][comp]); d['composite: z(|F|,lambda)']=z(np.abs(F[comp]),lam[m][comp])
    # bits 1,2: constant on classes (n mod 16, omega)?
    for bit in (1,2):
        v=(I[m]>>bit)&1; cls={}
        for a,b,c in zip(n[m]%16,om[m],v): cls.setdefault((int(a),int(b)),[]).append(int(c))
        big=[np.mean(x) for x in cls.values() if len(x)>=20]
        d[f'bit{bit}: classes, min/max mean']=[len(big),round(float(min(big)),3),round(float(max(big)),3)] if big else None
        d[f'bit{bit}: z vs lambda by n mod 4']=[z(v[n[m]%4==c].astype(float),lam[m][n[m]%4==c]) for c in (1,3)]
    out['k'][str(k)]=d
print(json.dumps(out,indent=0))
