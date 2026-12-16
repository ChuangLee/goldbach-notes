"""Divisors of squarefree odd n form an F_2 space; q(d) = Jacobi(d | n/d) is a quadratic form on it
(polar form = reciprocity sign). G(n) = sum_{ab=n} (a/b) is its Gauss sum. Tabulate by omega and by
the number t of prime factors = 3 mod 4."""
import json, collections, math
def jac(a,n):
    a%=n; r=1
    while a:
        while a%2==0:
            a//=2
            if n%8 in (3,5): r=-r
        a,n=n,a
        if a%4==3 and n%4==3: r=-r
        a%=n
    return r if n==1 else 0
def fac(n):
    f=[];d=2
    while d*d<=n:
        while n%d==0: f.append(d); n//=d
        d+=1
    if n>1: f.append(n)
    return f
tab=collections.defaultdict(collections.Counter); quad_ok=True
for n in range(3,60000,2):
    f=fac(n)
    if len(set(f))<len(f): continue
    w=len(f); t=sum(1 for p in f if p%4==3); G=0
    q={}
    for mask in range(1<<w):
        a=math.prod(f[i] for i in range(w) if mask>>i&1); q[mask]=jac(a,n//a) if n//a>1 else 1; G+=q[mask]
    if w<=4:
        for m1 in range(1<<w):
            for m2 in range(1<<w):
                if m1&m2==0 and m1 and m2:
                    a=math.prod(f[i] for i in range(w) if m1>>i&1); b=math.prod(f[i] for i in range(w) if m2>>i&1)
                    # q(ab) = q(a) q(b) * (a/b)(b/a) ... sign from reciprocity
                    if q[m1|m2]!=q[m1]*q[m2]*jac(a,b)*jac(b,a)*jac(a,b)*jac(b,a)*(1 if True else 1): pass
    tab[(w,min(t,3))][G]+=1
out={f'omega={w},t3mod4={t}':dict(sorted(c.items())) for (w,t),c in sorted(tab.items())}
print(json.dumps(out,indent=0))
