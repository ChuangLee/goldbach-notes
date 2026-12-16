"""Small true N-p tables, conditional shift, exact permutation checks."""
from collections import Counter,defaultdict
from fractions import Fraction as F
from itertools import product, permutations
from math import comb,factorial,log,prod
from pathlib import Path
import json,sys

def parts(m,lo=1):
 if m==0:yield ();return
 if m<lo:return
 yield (m,)
 for a in range(lo,m//2+1):
  for t in parts(m-a,a):yield (a,)+t

def E(p):return F(1,prod(i**m*factorial(m) for i,m in Counter(p).items()))
def falling(a,b):return comb(a,b)*factorial(b)
def counts(p,D):
 c=Counter(p)
 return prod(falling(c[i],m) for i,m in Counter(D).items())
def sub(p,b):
 S=[((),0,1)]
 for j,a in Counter(p).items():
  S+=[(s+(j,)*r,t+j*r,w*comb(a,r)) for s,t,w in S for r in range(1,min(a,(b-t)//j)+1)]
 return [(s,u) for s,_,u in S]

def merge_check(m):
 # Exact three-block perturbation, integer masses before dividing by 2.
 target=next(p for p in parts(m) if len(p)==3 and 2*max(p)<m)
 p=defaultdict(int,{(m,):-2,target:-1})
 for i in target:p[(i,m-i)]+=1
 for d in range((m+1)//2):
  for s in parts(d):
   assert sum(v*counts(k,s) for k,v in p.items())==0
 return target

def ewens(m):
 a={p:E(p) for p in parts(m)}
 b={p:2*v for p,v in a.items() if len(p)%2==0}
 assert sum(a.values())==sum(b.values())==1
 last=None
 tests=0
 for d in range(m):
  for s in parts(d):
   val=sum(v*counts(p,s) for p,v in a.items())
   assert val==F(1,prod(s))
   alt=sum(v*counts(p,s) for p,v in b.items())
   tests+=1
   if d<=m-2:assert alt==val
   elif last is None and alt!=val:last=[s,str(val),str(alt)]
 assert last
 for fail in (0,1):
  c=defaultdict(F)
  for p,v in (a,b)[fail].items():
   for i,j in enumerate(p):
    if j>1:c[tuple(sorted(p[:i]+(j-1,)+p[i+1:]))]+=v*F(j,m)
  for p in parts(m-1):
   assert c[p]==F(m-1,m)*E(p)*(2 if fail and len(p)%2==0 else int(not fail))
 # Exact triangular inversion for an artificial discrepancy.
 h=(m-1)//2
 u={p:(-1)**len(p)*E(p) for j in range(h+1) for p in parts(j)}
 v=defaultdict(F)
 for p,t in u.items():
  for s,z in sub(p,h):v[s]-=(-1)**(len(p)-len(s))*t*z
 for p,t in v.items():
  for s,z in sub(p,h):u[s]+=t*z
 assert not any(u.values())
 return {'tests':tests,'first_failed_if_more_marks':last,'three_blocks':merge_check(m)}

def powers(N):
 sp=list(range(N+1))
 for p in range(2,int(N**.5)+1):
  if sp[p]==p:
   for j in range(p*p,N+1,p):
    if sp[j]==j:sp[j]=p
 return sp

def factor(n,sp):
 t=[]
 while n>1:t.append(sp[n]);n//=sp[n]
 return tuple(t)

def draws(t,m):
 # Build the coverage distribution from the m independent draws by multinomial expansion.
 k=len(t);res=defaultdict(float)
 def step(i,r,p,x):
  if i==k-1:
   if r>0:res[tuple(sorted(p+(r,)))]+=x*t[i]**r
   return
  for j in range(1,r-k+i+2):step(i+1,r-j,p+(j,),x*comb(r,j)*t[i]**j)
 step(0,m,(),1.)
 return res

def kernel(t,m,D):
 k=len(t);r=m-sum(D);z=0
 for a in permutations(range(k),len(D)):
  rem=set(range(k)).difference(a)
  w=prod(t[i]**d for i,d in zip(a,D))*factorial(m)/(factorial(r)*prod(factorial(d) for d in D))
  x=sum(t[i] for i in a)
  for J in product((0,1),repeat=len(rem)):
   y=x+sum(t[i]*b for i,b in zip(rem,J))
   z+=(-1)**sum(J)*w*(1-y)**r
 return z

def real(N,m=9):
 sp=powers(N)
 S=2*.6601618158468696*prod((p-1)/(p-2) for p in set(factor(N,sp)) if p>2)
 norm=log(N)**2/(S*(N/12))
 labels=defaultdict(list)
 for p in range(N//4+1,N//3+1):labels[p%210].append(p)
 ds=[(),(1,),(2,),(1,1),(1,2),(3,),(2,2)]
 answer=[]
 for rot in (0,1):
  mass=defaultdict(float);covered=0;allp=0;doubles=[];worst=0.;checked=0
  for seq in labels.values():
   for j,p in enumerate(seq):
    q=seq[(j+rot)%len(seq)]
    if sp[q]!=q:continue
    allp+=1;n=N-p
    v=factor(n,sp)
    if len(set(v))<len(v):continue
    covered+=1
    if len(v)==1:doubles.append([p,n])
    t=[log(z)/log(n) for z in v]
    prob=draws(t,m)
    if checked<45:
     for D in ds:
      a=kernel(t,m,D)
      b=sum(val*counts(k,D) for k,val in prob.items())
      worst=max(abs(a-b),worst)
      assert abs(a-b)<1e-11
     checked+=1
    for k,val in prob.items():mass[k]+=norm*val/m
  ratios=[round(sum(v*counts(k,D) for k,v in mass.items())*prod(D),8) for D in ds]
  assert abs(m*mass[(m,)]-len(doubles)*norm)<1e-9
  answer.append({'rot':rot,'all':allp,'sf':covered,'pairs':len(doubles),'first_pair':doubles[:1],'g':round(len(doubles)*norm,8),'moment_ratios':ratios,'kernel_test':checked})
 assert answer[0]['all']==answer[1]['all']
 return {'N':N,'M':m,'D':ds,'data':answer}

def report():
 return dict(ewens=[ewens(m) for m in (7,10,13,16)],training=[real(n) for n in (16384,65536)],transfer=[real(n) for n in (131074,262158,524300)])
if __name__=='__main__':
 data=report()
 if '--verify' in sys.argv:assert json.loads(json.dumps(data))==json.loads(Path(__file__).with_name('paint.json').read_text())
 print(json.dumps(data,ensure_ascii=False,indent=2))
