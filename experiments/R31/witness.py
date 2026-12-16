"""R31 witness signs: replace '=' in ring axioms by the canonical bijection, take its sign.
power law: pi_k: x -> x^k on Z/n (a permutation iff n squarefree and gcd(k,p-1)=1 for all p|n).
Claim: sgn(pi_k on Z/n) = prod_{p|n} g_k(p), g_k(p)=sgn(pi_k on F_p), g_k a class function of p mod 4k
that is not a character => partial Liouville function."""
import sys, json, math
def sgn(perm):
    n=len(perm); seen=[False]*n; c=0
    for i in range(n):
        if not seen[i]:
            c+=1; j=i
            while not seen[j]: seen[j]=True; j=perm[j]
    return 1 if (n-c)%2==0 else -1
def fac(n):
    f=[];d=2
    while d*d<=n:
        while n%d==0: f.append(d); n//=d
        d+=1
    if n>1: f.append(n)
    return f
out={}
for k in (3,5,7,9,11,13,15):
    g={}; cls={}; bad=0; tested=0
    for p in range(3,400):
        if len(fac(p))==1 and math.gcd(k,p-1)==1:
            g[p]=sgn([pow(x,k,p) for x in range(p)])
            cls.setdefault(p%(4*k),set()).add(g[p])
    classfn=all(len(v)==1 for v in cls.values())
    for n in range(15,6000,2):
        f=fac(n)
        if len(f)>=2 and len(set(f))==len(f) and all(q in g for q in f):
            tested+=1
            s=sgn([pow(x,k,n) for x in range(n)]); pr=1
            for q in f: pr*=g[q]
            bad+= s!=pr
    # character test: is g multiplicative on residues mod 4k ?
    tab={c:next(iter(v)) for c,v in cls.items()}
    viol=[(a,b) for a in tab for b in tab if (a*b)%(4*k) in tab and tab[a]*tab[b]!=tab[(a*b)%(4*k)]]
    neg=[(a,b) for a in tab for b in tab if (a*b)%(4*k) in tab and tab[a]*tab[b]!=-tab[(a*b)%(4*k)]]
    # reduce to smallest modulus on which g is a class function
    minmod=None
    for M in range(1,4*k+1):
        if (4*k)%M==0:
            d={}
            if all(d.setdefault(c%M,v)==v for c,v in tab.items()): minmod=M;break
    out[k]={'class_fn_mod_4k':classfn,'min_modulus':minmod,'multiplicativity_checked':tested,'mismatch':bad,
            'is_character':len(viol)==0,'is_minus_character(lambda*chi)':len(neg)==0,
            'minus_classes':sorted({c%minmod for c,v in tab.items() if v==-1}),'plus_classes':sorted({c%minmod for c,v in tab.items() if v==1})}
# other axioms: commutativity of + (block swap), of x (lexicographic transpose), distributivity
def swap_add(a,b): return sgn([ (i+b) if i<a else i-a for i in range(a+b)])
def swap_mul(a,b): return sgn([ (i% b)*a + i//b for i in range(a*b)])   # (i,j)->(j,i) between lex orders
def distr(a,b,c):   # a*(b+c) lex by (a,then b+c)  vs  ab+ac lex by block then (a, .)
    perm=[]
    for i in range(a):
        for j in range(b+c):
            perm.append(i*b+j if j<b else a*b+i*c+(j-b))
    return sgn(perm)
R=range(1,9)
out['add_comm_is_(-1)^(ab)']=all(swap_add(a,b)==(-1)**(a*b) for a in R for b in R)
out['mul_comm_is_(-1)^(C(a,2)C(b,2))']=all(swap_mul(a,b)==(-1)**((a*(a-1)//2)*(b*(b-1)//2)) for a in R for b in R)
out['distr_is_(-1)^(C(a,2) b c)']=all(distr(a,b,c)==(-1)**((a*(a-1)//2)*b*c) for a in R for b in R for c in R)
print(json.dumps(out,indent=1))
