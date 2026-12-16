"""lambda(n) chi_-4(n) = sgn(x->x^k on Z/n), k=3 mod 4, n odd squarefree, gcd(k,phi(n))=1.
Direct check incl. inversion-number form, and what happens off the domain (non-bijective, non-squarefree)."""
import math, json
def fac(n):
    f=[];d=2
    while d*d<=n:
        while n%d==0: f.append(d); n//=d
        d+=1
    if n>1: f.append(n)
    return f
def sgn(perm):
    n=len(perm); seen=[False]*n; c=0
    for i in range(n):
        if not seen[i]:
            c+=1; j=i
            while not seen[j]: seen[j]=True; j=perm[j]
    return 1 if (n-c)%2==0 else -1
res={}
for k in (3,7,11,19,23,-1+4*0+3,43):
    ok=bad=0; byom={}
    for n in range(3,20001,2):
        f=fac(n)
        if len(set(f))<len(f): continue
        if any((q-1)%k==0 for q in f) or math.gcd(k,math.prod(q-1 for q in f))!=1: continue
        s=sgn([pow(x,k,n) for x in range(n)])
        t=(-1)**len(f)*(1 if n%4==1 else -1)
        ok+= s==t; bad+= s!=t
        byom[len(f)]=byom.get(len(f),0)+1
    res[k]={'ok':ok,'bad':bad,'by_omega':byom}
print(json.dumps(res))
