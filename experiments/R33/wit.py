"""R33 witness calculus, two witnesses that are NOT compatible with CRT (they use the order on [n]).
E(a,n): Euclidean-division witness. Write [n] in rows of length a (last row partial), read by columns.
        For a | n it is Zolotarev's transpose. For general a it witnesses n = q a + r.
X(g,p): discrete exponential x -> g^x mod p as a bijection {1..p-1} -> {1..p-1}.
Questions: is E(a,n) a known symbol (Jacobi, mod-4 data)? does either follow lambda on rough n?"""
import json, math, sys, numpy as np
def sgn(perm):
    n=len(perm); seen=bytearray(n); c=0
    for i in range(n):
        if not seen[i]:
            c+=1; j=i
            while not seen[j]: seen[j]=1; j=perm[j]
    return 1 if (n-c)%2==0 else -1
def E(a,n):
    order=sorted(range(n),key=lambda x:(x%a,x//a))   # column-major reading
    perm=[0]*n
    for rank,x in enumerate(order): perm[x]=rank
    return sgn(perm)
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
out={}
# 1. closed form hunt for E(a,n): depends on (a, q=n//a, r=n%a)?
tab={}
for a in range(2,40):
    for n in range(a+1,400):
        tab[(a,n)]=E(a,n)
# candidate: inversions = pairs (x<y) with (x%a,x//a) > (y%a,y//a) i.e. x%a > y%a  and x<y.
def cand(a,n):
    q,r=divmod(n,a)
    # count pairs with col(x)>col(y), x<y: rows i<j, cols c>d : full rows q with partial row of r
    inv=math.comb(q,2)*math.comb(a,2)            # among full rows
    inv+= q*sum(1 for d in range(r) for c in range(a) if c>d)   # full row i, partial row j
    return (-1)**inv
out['E_closed_form_ok']=all(tab[k]==cand(*k) for k in tab)
# 2. is E(a,n) for fixed a periodic in n? multiplicative? equal to Jacobi(a/n) or (n/a)?
per={}
for a in (3,5,7,11,13):
    seq=[tab[(a,n)] for n in range(a+1,400)]
    P=next((P for P in range(1,200) if all(seq[i]==seq[i+P] for i in range(len(seq)-P))),None)
    per[a]={'period_in_n':P,'agree_jacobi_a_n':round(float(np.mean([tab[(a,n)]==jac(a,n) for n in range(a+1,400) if n%2 and math.gcd(a,n)==1])),3)}
out['E_fixed_a']=per
# 3. Zolotarev product: pi_a (x->ax) = E-type transposes?  check sgn(x->ax on Z/n) == jacobi, and E(a,n)*E(n%a... ) Euclid recursion
def mulsgn(a,n): return sgn([a*x%n for x in range(n)])
out['zolotarev_ok']=all(mulsgn(a,n)==jac(a,n) for n in range(3,200,2) for a in range(2,n) if math.gcd(a,n)==1)
# 4. discrete exponential sign for primes
def primroot(p):
    f=set(fac(p-1))
    return next(g for g in range(2,p) if all(pow(g,(p-1)//q,p)!=1 for q in f))
rows=[]
for p in range(5,4000):
    if len(fac(p))>1: continue
    g=primroot(p)
    s=sgn([pow(g,x,p)-1 for x in range(1,p)])     # x in 1..p-1 -> g^x in 1..p-1
    half=1
    for i in range(1,(p-1)//2+1): half=half*i%p
    rows.append((p,g,s,p%8,1 if half==1 else (-1 if half==p-1 else 0), jac(g,p), jac(2,p)))
R=np.array(rows)
# normalise away the choice of g: changing g to g^t multiplies by sign of x->tx on Z/(p-1); use least primitive root, look for class dependence
cls={}
for p,g,s,m8,half,jg,j2 in rows: cls.setdefault(m8,[]).append(s)
out['dexp_sign_mean_by_p_mod_8']={int(k):[round(float(np.mean(v)),3),len(v)] for k,v in sorted(cls.items())}
# invariant version: product over ALL primitive roots is too costly; instead compare s with ((p-1)/2)! sign for p=3 mod 4 (Mordell: tied to h(-p) mod 4)
m3=[(s,half) for p,g,s,m8,half,jg,j2 in rows if p%4==3]
out['dexp_vs_half_factorial_p3mod4']=round(float(np.mean([a==b for a,b in m3])),3)
m3b=[(s*((-1)**((p-3)//4)),half) for p,g,s,m8,half,jg,j2 in rows if p%4==3]
out['dexp_times_class_vs_half_factorial']=round(float(np.mean([a==b for a,b in m3b])),3)
json.dump(rows,open('experiments/R33/dexp_rows.json','w'))
print(json.dumps(out,indent=1))
