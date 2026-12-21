# R70 对角算术张量 II。内存：整数矩阵至多 60x120，python 大整数，<100MB。
#  (1) 平移刻画: T_a=(1+D)^a 在 Int_{<a}=Z[D]/D^a 上 ≡1 mod m 的最大 m = e^{Λ(a)}
#  (2) 行列式: det[C(a_j,i)]_{i=1..K} = prod(a_j) V(A) / prod_{i<=K} i!   =>  A=(X,2X] 时为 C(2X,X)
#  (3) 对角格: L_A = { (f(a))_{a in A} : f 整值, f(0)=0, deg<=X },  A⊂(X,2X].  检验 L_A = ⊕ e^{Λ(a)} Z
#  (4) Witt: w_n(a)=Σ_{d|n} d a_d^{n/d} ≡ a_1^n (mod n) 对所有 a  ⟺ n 素
#  (5) 环层的耦合: 行 a 与行 N-a 的乘积落在行 N。读 I_a·I_{N-a} 在 Z/(a(N-a)) 中是否为 0  ⟺ a、N-a 同为素
import sys, json, random
from math import comb, gcd, log, factorial
from fractions import Fraction
from functools import reduce
def sieve(n):
    s=bytearray([1])*(n+1); s[:2]=b'\0\0'
    for i in range(2,int(n**.5)+1):
        if s[i]: s[i*i::i]=bytearray(len(s[i*i::i]))
    return s
def Lam(n):                      # e^{Λ(n)}
    for p in range(2,n+1):
        if n%p==0:
            while n%p==0: n//=p
            return p if n==1 else 1
    return 1
def det(M):                      # Bareiss
    M=[r[:] for r in M]; n=len(M); s=1; prev=1
    for k in range(n-1):
        if M[k][k]==0:
            for i in range(k+1,n):
                if M[i][k]: M[k],M[i]=M[i],M[k]; s=-s; break
            else: return 0
        for i in range(k+1,n):
            for j in range(k+1,n): M[i][j]=(M[i][j]*M[k][k]-M[i][k]*M[k][j])//prev
        prev=M[k][k]
    return s*M[-1][-1]
def rank_mod(M,p):
    M=[[x%p for x in r] for r in M]; r=0; n=len(M); m=len(M[0])
    for c in range(m):
        piv=next((i for i in range(r,n) if M[i][c]),None)
        if piv is None: continue
        M[r],M[piv]=M[piv],M[r]; inv=pow(M[r][c],-1,p)
        M[r]=[x*inv%p for x in M[r]]
        for i in range(n):
            if i!=r and M[i][c]:
                f=M[i][c]; M[i]=[(x-f*y)%p for x,y in zip(M[i],M[r])]
        r+=1
        if r==n: break
    return r
out={}
# (1)
out['translation_fail']=[a for a in range(2,400) if reduce(gcd,[comb(a,i) for i in range(1,a)])!=Lam(a)]
# (2)
chk=[]
for X in (5,8,12,20):
    A=list(range(X+1,2*X+1)); d=det([[comb(a,i) for i in range(1,X+1)] for a in A]); chk.append((X,d==comb(2*X,X)))
random.seed(1)
for _ in range(4):
    A=sorted(random.sample(range(30,60),8)); K=len(A)
    d=det([[comb(a,i) for i in range(1,K+1)] for a in A])
    V=reduce(lambda x,y:x*y,[A[k]-A[j] for j in range(K) for k in range(j+1,K)])
    f=Fraction(reduce(lambda x,y:x*y,A)*V, reduce(lambda x,y:x*y,[factorial(i) for i in range(1,K+1)]))
    chk.append((A,d==f))
out['det_identity']=chk
out['chebyshev_c']=2*log(2)
# (3) 对角格的协体积 = K 阶子式的 gcd。用随机整列组合的行列式取 gcd。
P=sieve(4000); lat=[]
def lattice_index(A,X,trials=6):
    K=len(A); M=[[comb(a,i) for i in range(1,X+1)] for a in A]; g=0
    for t in range(trials):
        V=[[random.randint(-3,3) for _ in range(K)] for _ in range(X)]
        MV=[[sum(M[r][i]*V[i][c] for i in range(X)) for c in range(K)] for r in range(K)]
        g=gcd(g,abs(det(MV)))
    tgt=reduce(lambda x,y:x*y,[Lam(a) for a in A],1)
    return g, tgt
for X in (20,40,60):
    for name,A in (('all',list(range(X+1,2*X+1))),('primes',[a for a in range(X+1,2*X+1) if P[a]]),
                   ('random',sorted(random.sample(range(X+1,2*X+1),X//3)))):
        g,t=lattice_index(A,X); lat.append(dict(X=X,A=name,K=len(A),gcd_minors_over_target=str(Fraction(g,t))))
# Goldbach 行集: A={N-p}, {p} 合并, N=2X+2 附近
for N in (62,98,122):
    X=N//2
    A=sorted({a for p in range(3,N) if P[p] for a in (p,) if a>X and a<=2*X})
    B=sorted({N-p for p in range(3,X) if P[p] and N-p<=2*X})
    g,t=lattice_index(sorted(set(A)|set(B)),X); lat.append(dict(N=N,A='P ∪ (N-P)',K=len(set(A)|set(B)),gcd_minors_over_target=str(Fraction(g,t))))
out['lattice']=lat
# (4)
def divs(n): return [d for d in range(1,n+1) if n%d==0]
bad=[]
for n in range(2,200):
    ok=True
    for d in divs(n):                       # a = V_d[1]: 只有 a_d=1
        w=d; a1=1 if d==1 else 0
        if (w-a1)%n: ok=False
    if ok!=bool(P[n]): bad.append(n)
out['witt_fail']=bad
# (5)
ring=[]
for N in (60,128,210,256,1000):
    cnt=0; tot=0; mism=0
    for a in range(2,N-1):
        b=N-a; m=a*b
        Ia=[comb(a,i)%m for i in range(a+1)]; Ia[0]=Ia[a]=0
        Ib=[comb(b,i)%m for i in range(b+1)]; Ib[0]=Ib[b]=0
        # 乘积是否在 Z/m 中恒零: 只需 content(Ia)*content(Ib) ≡ 0 mod m
        ca=reduce(gcd,[comb(a,i) for i in range(1,a)]); cb=reduce(gcd,[comb(b,i) for i in range(1,b)])
        z=(ca*cb)%m==0
        both=bool(P[a] and P[b]); tot+=both; cnt+=z; mism+=(z!=both)
    ring.append(dict(N=N,zero_rows=cnt,goldbach_ordered=tot,mismatch=mism))
out['ring_layer']=ring
json.dump(out,open(sys.argv[1],'w'),indent=1,ensure_ascii=False,default=str); print(json.dumps(out,ensure_ascii=False,default=str))
