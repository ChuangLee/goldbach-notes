# L22: dilation spectrum of the divisor-problem and circle-problem error terms. Predictions: PREDICTIONS.txt (written before running).
# RUN: tools/run-limited.sh -m 2 python3 experiments/L22-spectrum/lat.py   Memory: two float32 memmaps (256MB each) + slices < 600MB.
import numpy as np, math
M=64_000_000
d="experiments/L22-spectrum/data/"
def loc_div(p,j):
    x=p**-1.5; return p**(-0.75*j)*(1+j*(1-x)/(1+x))
def loc_cir(p,j):
    if p==2: return 2**(-0.75*j)
    if p%4==1: return loc_div(p,j)
    return p**(-0.75*j) if j%2==0 else 0.0
def fac(k):
    out=[];p=2
    while k>1:
        j=0
        while k%p==0: k//=p;j+=1
        if j: out.append((p,j))
        p+=1
    return out
def pred(k,loc):
    r=1.0
    for p,j in fac(k): r*=loc(p,j)
    return r
X0,X1=1_000_000,4_000_000
for name,loc in (("D",loc_div),("P",loc_cir)):
    A=np.memmap(d+name+".f32",dtype=np.float32,mode="r")
    x=np.arange(X0,X1,dtype=np.float64)
    a=A[X0:X1].astype(np.float64)/x**0.25
    a-=a.mean()
    print("#",name,"window x in [%g,%g)  var=%.4f"%(X0,X1,a.var()), "(Cramer const: divisor %.4f ; circle: see note)"%(2.612375**4/(4*math.pi**2*1.2020569)))
    print("# k   pred    f=cov/var(1sigma)   pearson")
    for k in [2,3,4,5,6,7,8,9,10,11,12,13,15,16]:
        b=A[k*X0:k*X1:k].astype(np.float64)/(k*x)**0.25; b-=b.mean()
        nb=20; idx=np.array_split(np.arange(len(a)),nb)
        ab=np.array([ (a[i]*b[i]).sum() for i in idx]); aa=np.array([(a[i]**2).sum() for i in idx]); bb=np.array([(b[i]**2).sum() for i in idx])
        f=ab.sum()/aa.sum(); jk=np.array([(ab.sum()-ab[i])/(aa.sum()-aa[i]) for i in range(nb)])
        se=math.sqrt((nb-1)/nb*((jk-jk.mean())**2).sum())
        print("%3d  %.4f   %+.4f(%.4f)   %+.4f"%(k,pred(k,loc),f,se,ab.sum()/math.sqrt(aa.sum()*bb.sum())))
