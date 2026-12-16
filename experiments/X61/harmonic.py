"""在实反射表上核验整数谐波、一次低模归一和有限傅里叶截断。"""
from pathlib import Path
from math import pi,sin,cos,log,prod,isqrt
import sys,json,hashlib
from table import primes

def factor_squarefree(n,P):
    f=[]
    for p in P:
        if p*p>n:break
        if n%p==0:
            f.append(p);n//=p
            if n%p==0:return None
    if n>1:f.append(n)
    return f
def cut(t):
    if t>=.5:return 0.
    c=cos(2*pi*t)
    return -.5-.75*c+.25*c**3
def difference(ts,fn):
    cells=[(0.,1)]
    for t in ts:cells.extend((x+t,-s) for x,s in cells[:])
    return sum(s*fn(x) for x,s in cells)
def rounded(z):return round(z,8)
def test(X,N,P,prime,M):
    A=67*X//100;B=(98*X-1)//100
    S=2*prod(1-1/(p-1)**2 for p in P if 2<p<=N)*prod((p-1)/(p-2) for p in P if 2<p<=N and N%p==0)
    K=.31*X*S/log(X)**2
    c=[0.]* (M+1);d=[0.]*9
    lo=0.;truth=raw=0
    tr=hashlib.sha256()
    for n in range(A+1,B+1):
        if not prime[N-n]:continue
        f=factor_squarefree(n,P)
        if f is None:continue
        assert n==prod(f)
        tr.update(f'{n}\n'.encode())
        raw+=1
        if len(f)==1:
            truth+=1
            lo+=1
            continue
        logn=log(n)
        ts=[log(p)/logn for p in f]
        assert abs(sum(ts)-1)<1.e-12
        lo-=difference(ts,cut)
        k=len(ts);odd=k%2
        for m in range(1,M+1):
            sign=(-1)**(m+(k-1)//2)
            z=sign*prod(2*sin(pi*m*t) for t in ts)/(2*pi*m)
            if (odd and m%2==0) or (not odd and m%2==1):
                c[m]+=z
            if m==1 and n%173==0:
                v=difference(ts,lambda t:complex(cos(2*pi*t),-sin(2*pi*t)))/(2j*pi)
                assert abs(z-(v.real if odd else v.imag))<1.e-10
        if not odd:
            for m in range(len(d)):
                d[m]-=difference(ts,lambda t:sin(pi*t)*cos(2*pi*m*t))/pi
    c=[z/K for z in c];d=[z/K for z in d]
    def score(R):
        return 9*pi/16*c[1]-3*pi/16*c[3]+6/5*c[2]-sum(18*c[m]/((m*m-1)*(m*m-9)) for m in range(4,R+1,2))
    offsets=[c[1],-c[3],c[2]-1]+[1-c[m] for m in range(4,17,2)]
    out=dict(X=X,N=N,raw=raw,true_pairs=truth,K=rounded(K),G=rounded(truth/K),
             w=rounded(lo/K),trunc16=rounded(score(16)),trunc32=rounded(score(32)),
             combined16=rounded(score(16)+lo/K),combined32=rounded(score(32)+lo/K),
             error16=rounded(score(16)+lo/K-truth/K),error32=rounded(score(32)+lo/K-truth/K),
             worst_one_sided=rounded(min(offsets)),passed=min(offsets)>=-.25,
             C_evenRe_oddIm=list(map(rounded,c[1:])),D=list(map(rounded,d)),
             rows_sha256=tr.hexdigest())
    print(N,truth,out['G'],out['w'],out['trunc16'],out['error16'],out['error32'],out['worst_one_sided'])
    return out
def main():
    path=Path(__file__).with_name('harmonic.json')
    cases=[(65536,102400),(131072,202000),(262144,405400),(524288,807600),(1048576,1615460),(1048576,1647030)]
    P=primes(max(n for _,n in cases));prime=bytearray(P[-1]+1)
    for p in P:prime[p]=1
    values=[test(x,n,P,prime,32) for x,n in cases]
    if '--verify' in sys.argv:
        assert values==json.loads(path.read_text())
    else:path.write_text(json.dumps(values,indent=2)+'\n')
if __name__=='__main__':main()
