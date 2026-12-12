# L17: the small-norm orbits (a even): list all decompositions alpha = beta + beta~ with both totally positive,
# and say why each fails/succeeds.  Element c+d*sqrt2 (totally positive) is: unit if norm 1; prime if norm is a
# rational prime (2 or = +-1 mod 8) or norm = p^2 with p = +-3 mod 8 inert and p | c, p | d.
import math
def isp(n): return n>1 and all(n%k for k in range(2,math.isqrt(n)+1))
def kind(c,d):
    n=c*c-2*d*d
    if n==1: return "unit"
    if isp(n): return "prime(N=%d)"%n
    r=math.isqrt(n)
    if r*r==n and isp(r) and r%8 in (3,5) and c%r==0 and d%r==0: return "prime(inert %d)"%r
    return "comp(N=%d)"%n
for a in range(2,13,2):
    for b in range(-(a-1)//2,a//2+1):
        n=a*a-2*b*b
        if n>40: continue
        cand=[]
        for c in range(1,a):
            for d in range(-c,c+1):
                if 2*d*d<c*c and 2*(b-d)**2<(a-c)**2: cand.append(((c,d),(a-c,b-d)))
        good=sum(kind(*x).startswith("prime") and kind(*y).startswith("prime") for x,y in cand)
        print("norm %2d alpha=(%d,%d): %d ordered splittings, %d prime-prime: "%(n,a,b,len(cand),good)+"; ".join("%s+%s"%(kind(*x),kind(*y)) for x,y in cand if x<=y))
