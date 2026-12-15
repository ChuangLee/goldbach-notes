from fractions import Fraction as Q
from math import isqrt
from collections import Counter

def gram(v,rows):
 g=[[Q(0)]*len(v) for _ in v]
 ix={k:i for i,k in enumerate(v)}
 for source,target,den in rows:
    row=Counter()
    if target in ix:row[ix[target]]+=1
    if source in ix:row[ix[source]]-=Q(1,den)
    for i,v1 in row.items():
     for j,v2 in row.items():g[i][j]+=v1*v2
 return g

def inertia(A):
 # returns (#negative,#zero,#positive), via exact Schur complements
 A=[row[:] for row in A]; n=len(A); cnt=[0,0,0]
 for k in range(n):
    if A[k][k]==0:
        j=next((j for j in range(k+1,n) if A[k][j]),None)
        if j is None:cnt[1]+=1;continue
        # replace basis e_k by e_k + l e_j with nonzero norm
        l=1 if 2*A[k][j]+A[j][j]!=0 else -1
        A[k][k]=2*l*A[k][j]+A[j][j]
        for m in range(k+1,n):
            A[k][m]=A[m][k]=A[k][m]+l*A[j][m]
    t=A[k][k]; cnt[2 if t>0 else 0]+=1
    ix=[i for i in range(k+1,n) if A[k][i]]
    for z,i in enumerate(ix):
        c=A[k][i]/t
        for j in ix[z:]:
            A[i][j]=A[j][i]=A[i][j]-c*A[k][j]
 return tuple(cnt)

def prime(x):
 return x>=2 and all(x%p for p in range(2,isqrt(x)+1))
def test(n):
 fold=lambda x:min(x,n-x)
 v=list(range(3,n//2+1,2))
 rows=[(fold(b),fold(a*b),a) for a in range(3,isqrt(n)+1,2) for b in range(a,n//a+1,2)]
 g=gram(v,rows)
 null=inertia(g)[1]
 for i,k in enumerate(v):
    g[i][i]-=Q(1 if 2*k==n else 2,25)
 small=inertia(g)[0]
 for i,k in enumerate(v):
    g[i][i]-=(1 if 2*k==n else 2)*(Q(1,8)-Q(1,25))
 exact,at_boundary,_=inertia(g)
 pairs=[p for p in v if prime(p) and prime(n-p)]
 mid=sum(3*p>n for p in pairs)
 assert mid<=null<=small<=exact==len(pairs) and at_boundary==0
 return mid,null,small,len(pairs)
def diamonds():
 roots=(17,19)
 v=[i*r for r in roots for i in (1,3,5,15)]
 def calc(swap):
    rows=[]
    for r in roots:
        rows.extend([(r,3*r,3),(r,5*r,5),(3*r,15*r,5),(5*r,15*(36-r if swap else r),3)])
    G=gram(v,rows)
    return inertia(G)[1], [G[i][i] for i in range(len(v))]
 b,c=calc(False),calc(True)
 assert b[1]==c[1] and b[0]==2 and c[0]==1
 return b[0], c[0]
if __name__=='__main__':
 print('diamonds',diamonds())
 cnt=Counter(); examples={}
 for n in range(6,422,2):
    m,k,s,g=test(n)
    key=m<k,k<s,s<g
    if key not in examples: examples[key]=(n,m,k,s,g)
    cnt[key]+=1
 print(cnt)
 print(examples)
 print('50',test(50))
