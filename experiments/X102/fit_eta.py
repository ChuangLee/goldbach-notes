"""Five-coefficient candidate search. Only the rational certificate is used."""
from random import Random
from fractions import Fraction as F
from sys import argv
from math import comb
from cap_eta import verify

def exact(t,e):
    k=len(t);out=[1]+[0]*8
    for x in t:
        co=[0]+[x*sum((-1)**r*comb(j,r)*(x-r/3-(j-r)*e)**(j-1)
                       for r in range(j+1) if x-r/3-(j-r)*e>0) for j in range(1,10-k)]
        out=[sum(comb(n,j)*co[j]*out[n-j] for j in range(1,min(n+1,10-k))) for n in range(9)]
    return out[4:]

def solve(A,b):
    M=[list(row)+[v] for row,v in zip(A,b)]
    n=len(M)
    for i in range(n):
        r=max(range(i,n),key=lambda j:abs(M[j][i]))
        M[r],M[i]=M[i],M[r]
        M[i]=[x/M[i][i] for x in M[i]]
        for j in range(n):
            if j!=i:M[j]=[x-y*M[j][i] for x,y in zip(M[j],M[i])]
    return [m[-1] for m in M]

def dot(a,b):return sum(x*y for x,y in zip(a,b))
def dual(Fs,p):
    A=[[float(i==j)/3000 for j in range(5)] for i in range(5)]
    for _ in range(500):
        q=solve(A,[1]*5)
        y=solve(zip(*A),p)
        row=max(Fs,key=lambda v:abs(dot(q,v)))
        val=dot(q,row)
        if abs(val)<1+1e-9:return q,dot(p,q),A
        if val<0:row=[-v for v in row]
        c=solve(zip(*A),row)
        i=min((i for i,t in enumerate(c) if t>1e-10),key=lambda i:y[i]/c[i])
        A[i]=row
    raise RuntimeError("cycle")

def fit(e):
    R=Random(87783)
    p=exact([1],e)
    Fset=[]
    for k in range(2,9):
        candidates=[[1/k]*k]
        for _ in range(420 if k<5 else 120):
            n=_%(k-1)
            a=[R.choice([e+1e-8,1/3-1e-8,1/3+1e-8,1/3+e,2*e,3*e]) for i in range(n)]
            rem=1-sum(a)-(k-n)*e
            if rem<=0:continue
            z=[R.expovariate(1) for i in range(k-n)]
            candidates.append(a+[e+rem*u/sum(z) for u in z])
        if k==2:candidates.extend([[i/900,1-i/900] for i in range(1,450)])
        if k==3:
            for i in range(1,200):
                for s in (1/3-1e-8,1/3+1e-8,e+1e-8,1/3+e):
                    candidates.append([s,(1-s)*i/400,(1-s)*(1-i/400)])
        for t in candidates:
            if min(t)>e:Fset.append(exact(t,e))
    q,v,A=dual(Fset,p)
    return [0]*4+[round(z*1e7) for z in q],1/v

if __name__=='__main__':
    for s in argv[1:]:
        e=F(s)
        q,v=fit(float(e))
        print(s,q,v,flush=True)
