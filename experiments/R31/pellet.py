"""(a) self power: sgn(x->x^n on Z/n) = -lambda(n) for n=3 mod 4 squarefree, gcd(n,phi(n))=1.
(b) function field twin: sgn of Frobenius x->x^q on the SET F_q[T]/(f), f squarefree monic,
    equals chi_-4(q)^(deg f - omega(f)); for q=3 mod 4 this is Pellet's sign (-1)^deg * mu(f)."""
import math, json, itertools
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
out={}
ok=bad=0; dom=tot=0
for n in range(3,60000,4):
    f=fac(n)
    if len(set(f))<len(f): continue
    tot+=1
    if math.gcd(n,math.prod(q-1 for q in f))!=1: continue
    dom+=1
    s=sgn([pow(x,n,n) for x in range(n)])
    if s==-(-1)**len(f): ok+=1
    else: bad+=1
out['self_power']={'ok':ok,'bad':bad,'domain_fraction':round(dom/tot,4)}
# (b)
def pmulmod(a,b,f,q):
    d=len(f)-1; r=[0]*(2*d-1)
    for i,x in enumerate(a):
        if x:
            for j,y in enumerate(b): r[i+j]=(r[i+j]+x*y)%q
    for i in range(2*d-2,d-1,-1):
        c=r[i]
        if c:
            for j in range(d+1): r[i-d+j]=(r[i-d+j]-c*f[j])%q
    return r[:d]
def ppow(a,e,f,q):
    d=len(f)-1; r=[1]+[0]*(d-1)
    while e:
        if e&1: r=pmulmod(r,a,f,q)
        a=pmulmod(a,a,f,q); e>>=1
    return r
def pfactor_count(f,q):
    # number of irreducible factors via brute force division by monic polys, and squarefree test
    f=f[:]; cnt=0; sqf=True; d=1
    def divmod_(a,b):
        a=a[:]; qq=[0]*(max(len(a)-len(b)+1,1))
        while len(a)>=len(b) and any(a):
            c=a[-1]; s=len(a)-len(b); qq[s]=c
            for j in range(len(b)): a[s+j]=(a[s+j]-c*b[j])%q
            a.pop()
        return qq,a
    while len(f)-1>=2*d or True:
        if len(f)-1<d: break
        found=False
        for tail in itertools.product(range(q),repeat=d):
            g=list(tail)+[1]
            if len(f)-1<d: break
            qq,r=divmod_(f,g)
            while not any(r) and len(f)-1>=d:
                cnt+=1; f=qq[:len(f)-d]; 
                qq2,r2=divmod_(f,g) if len(f)-1>=d else (None,[1])
                if not any(r2): sqf=False
                qq,r=qq2,r2
        d+=1
        if len(f)==1: break
    return cnt,sqf
res={}
for q in (3,5,7):
    for deg in (2,3,4) if q<7 else (2,3):
        ok=bad=0
        for tail in itertools.product(range(q),repeat=deg):
            f=list(tail)+[1]
            w,sqf=pfactor_count(f,q)
            if not sqf: continue
            els=list(itertools.product(range(q),repeat=deg)); idx={e:i for i,e in enumerate(els)}
            perm=[idx[tuple(ppow(list(e),q,f,q))] for e in els]
            if sorted(perm)!=list(range(len(els))): bad+=1; continue
            s=sgn(perm); chi=1 if q%4==1 else -1
            if s==chi**(deg-w): ok+=1
            else: bad+=1
        res[f'q{q}_deg{deg}']=[ok,bad]
out['function_field']=res
print(json.dumps(out))
