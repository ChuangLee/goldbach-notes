# 对角算术张量的最小原型。内存：N<=2e5 的若干 python 整数表，<200MB。
#  D_a = (Z/a)[C_a] = Z[x]/(a, x^a-1), u = 1+x.   defect(a) = u^a - 2 in D_a.
#  folded label matrix  B_N = sum_{l prime < N} e_{min(l,N-l)} (x) e_l ;  r(N) = pi(N-1) - rank(B_N)  [l != N/2]
import sys, json
from math import comb
def defect(a):                      # coefficients of u^a - 2 in D_a
    v=[0]*a
    for i in range(a+1): v[i%a]=(v[i%a]+comb(a,i))%a
    v[0]=(v[0]-2)%a
    return v
def primes(n):
    s=bytearray([1])*(n+1); s[:2]=b'\0\0'
    for i in range(2,int(n**.5)+1):
        if s[i]: s[i*i::i]=bytearray(len(s[i*i::i]))
    return s
out={}
# (1) defect(a)==0  <=>  a prime
P=primes(1500)
bad=[a for a in range(2,1500) if (not any(defect(a)))!=bool(P[a])]
out['defect_zero_iff_prime_fail']=bad
# (2) composite a=p*q: support of the defect and its reductions
ex={}
for a in (15,21,35,77,91,143):
    d=defect(a); ex[a]=dict(support=sum(1 for c in d if c), nonzero_positions_gcd=__import__('functools').reduce(__import__('math').gcd,[i for i,c in enumerate(d) if c]))
out['composite_defect']=ex
# (3) fold: r(N) = #primes - #distinct folded labels
P=primes(200000); rows=[]
for N in (1000,10000,100000,199998):
    pr=[l for l in range(3,N-1) if P[l]]
    fold={min(l,N-l) for l in pr}
    r=sum(1 for l in pr if l<=N//2 and P[N-l])
    rows.append(dict(N=N,primes=len(pr),rank_B=len(fold),collisions=len(pr)-len(fold),r_unordered=r))
out['fold']=rows
json.dump(out,open(sys.argv[1],'w'),indent=1,ensure_ascii=False); print(json.dumps(out,ensure_ascii=False))
