"""Exact finite checks of shared colours and exchange symmetry in SAMPLING.md."""
from fractions import Fraction as F
from itertools import combinations, permutations, product
from json import dumps
import numpy as np

def reach(k,m,N,q,seed):
    # One real vector with two integral coordinates on each ordered tuple.
    P=list(range(N))
    def W(t):
        return [sum((a+2)*(x+1)**(2+b) for a,x in enumerate(t))+seed for b in range(2)]
    Wtab={t:tuple((v%7)-3 for v in W(t)) for t in permutations(P,k)}
    def labels(A):
        dic={}
        for f in product(range(m),repeat=len(A)):
            z=dict(zip(A,f))
            arr=[0]*(2*m**k)
            for t in permutations(A,k):
                i=sum(z[x]*m**a for a,x in enumerate(t))
                for j,w in enumerate(Wtab[t]):
                    arr[2*i+j]+=w
            dic.setdefault(tuple(arr),f)
        return list(dic)
    full=np.asarray(labels(P),np.int64)*q**k
    dirs=[]
    for A in combinations(P,q):
        sub=np.asarray(labels(A),np.int64)*N**k
        diff=np.abs(full[:,None,:]-sub[None,:,:]).sum(2)
        dx,dy=map(int,[diff.min(0).max(),diff.min(1).max()])
        dirs.append([dx,dy])
    h=sum(max(x) for x in dirs)
    den=(N*q)**k*len(dirs)
    return dict(k=k,m=m,N=N,q=q,samples=len(dirs),population=len(full),
                mean_H=str(F(h,den)),mean_directed=[str(F(sum(r[i] for r in dirs),den)) for i in range(2)])
def symmetry(k,seed):
    # Binary labels with slotwise deletion. Two pairs (0,1) and (2,3), common vertex 4.
    q=3
    P=tuple(range(5))
    r=np.random.default_rng(seed)
    W=r.integers(-7,8,(5,)*k+(2,)*k)
    def scores(U):
        labels=np.array(list(product(range(3),repeat=len(U)*(k-1))),np.int32).reshape(-1,k-1,len(U))
        gr=np.zeros((len(labels),2,5),np.int32)
        for tup in permutations(range(len(U)),k-1):
            c=tuple(labels[:,a,i] for a,i in enumerate(tup))
            valid=np.logical_and.reduce([v<2 for v in c])
            c=tuple(v[valid] for v in c)
            y=tuple(U[i] for i in tup)
            for x in P:
                if x not in y:
                    for a in [0,1]:
                        gr[valid,a,x]+=W[y+(x,)+c+(a,)]
        z=gr.max(1)
        delta=z[:,::2][:,:2]-z[:,1::2]
        return {r:int(abs(delta@np.array(r)).max()) for r in product((-1,1),repeat=2)}
    full=scores(P)
    def compare(expanded):
        base=rad=0
        for s in product((-1,1),repeat=2):
            U=(int(s[0]<0),2+int(s[1]<0),4)
            sc=full if expanded else scores(U)
            base+=sc[s]*4
            rad+=sum(sc.values())
        den=16*q**(k-1)
        return [str(F(z,den)) for z in [base,rad]]
    unaug,aug=compare(False),compare(True)
    assert aug[0]==aug[1]
    return dict(k=k,seed=seed,unaugmented=unaug,augmented=aug)
def inconsistent():
    # Every ordered pair has payoff 1 for (red, blue), 0 otherwise.
    # One label per vertex wins at most floor(n^2/4) ordered pairs.
    n=6
    shared=max(sum(x[i]==0 and x[j]==1 for i,j in permutations(range(n),2))
               for x in product(range(2),repeat=n))
    assert shared==n*n//4
    return dict(n=n,shared=shared,separate=n*(n-1))
if __name__=='__main__':
    exchange=[symmetry(k,seed) for k,seed in [(2,11),(3,54),(3,171)]]
    assert any(r['unaugmented'][0]!=r['unaugmented'][1] for r in exchange)
    print(dumps(dict(shared= [reach(2,2,6,4,9),reach(3,2,6,4,17),reach(2,3,5,3,111)],
                     exchange=exchange,control=inconsistent()),sort_keys=True,indent=2))
