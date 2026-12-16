"""Six-row, genuine prime-factor certificates. Standard Python. No prime complement filter."""
from bisect import bisect_right
from collections import Counter,defaultdict
from hashlib import sha256
from itertools import chain
from math import log,isqrt
from pathlib import Path
import json, lzma, random, struct, sys
def primes(x):
 sieve=bytearray([1])*(x+1);sieve[:2]=b'\x00\x00'
 for p in range(2,isqrt(x)+1):
  if sieve[p]:sieve[p*p::p]=bytes((x-p*p)//p+1)
 return [p for p in range(2,x+1) if sieve[p]]
def sub(P,x,y):
 return P[bisect_right(P,x):bisect_right(P,y)]
def ftable():
 result={}
 for b in (1,2):
  data=lzma.decompress(Path(__file__).with_name('tri990-2-%s.bin.xz'%b).read_bytes())
  vals=iter(v[0]/10**6 for v in struct.iter_unpack('<Q',data))
  for i in range(2,988):
   for j in range(i,988):
    k=1980-b-i-j
    if j<=k<988:result[(i,j,k)]=next(vals)
  assert next(vals,None) is None
 return result
def check(six,X,U):
 p,q,r,P,Q,R,a,b=six
 plus=[p*q*r,a,b];minus=[p*P,q*Q,r*R]
 assert p<q<r<=U<min(P,Q,R,a,b)
 assert min(p*q,p*r,q*r)>U
 assert len(set(plus+minus))==6 and min(plus+minus)>X//2 and max(plus+minus)<=X
 def small(k):
  return Counter(d for n in k for d in range(1,U+1) if n%d==0)
 assert small(plus)==small(minus)
 return plus,minus
def sample(P,g,x,mode):
 rng=random.Random(x+581);L=log(x)
 u=int(x**.501)
 while (u+1)**1000<=x**501:u+=1
 while u**1000>x**501:u-=1
 large=sub(P,x//2,x)
 short=P[:bisect_right(P,x//u)]
 counts={p:bisect_right(P,x//p)-bisect_right(P,max(u,x//(p*2))) for p in short}
 cells=[];cand=0
 for i,p in enumerate(short):
  for j in range(i+1,len(short)):
   q=short[j];pq=p*q
   if pq<=u or pq*short[-1]<=x//2:continue
   if pq*q>=x:break
   for r in sub(short,max(q,x//(2*pq)),x//pq):
    cand+=1
    if mode=='greedy':
     cells.append((p,q,r));continue
    # At these small X, normalize a candidate by its own log. Recheck all divisors.
    a,b,c=(log(z)/log(pq*r) for z in (p,q,r))
    if rng.random()<a*b*c*g.get((int(a*1980),int(b*1980),int(c*1980)),0):cells.append((p,q,r))
 rng.shuffle(cells)
 used=Counter();witnesses=[];S=set();d=sha256()
 for p,q,r in cells:
  if len(large)<2:break
  if any(used[z]>=counts[z] for z in (p,q,r)):continue
  rest=[]
  for z in (p,q,r):
   rest.append(P[bisect_right(P,x//z)-used[z]-1]);used[z]+=1
  six=(p,q,r,*rest,large.pop(),large.pop())
  pos,neg=check(six,x,u)
  assert not S.intersection(pos+neg)
  S.update(pos+neg);d.update((str(six)+'\n').encode())
  witnesses.append(six)
 first=witnesses[0]
 pp,mm=check(first,x,u)
 # Moving one matched negative row to a true unused prime keeps the total and breaks divisibility by p.
 alt=mm[:];alt[0]=large[-1]
 assert len(alt)==len(pp)
 assert sum(n%first[0]==0 for n in pp)-sum(n%first[0]==0 for n in alt)==1
 return dict(X=x,U=u,mode=mode,candidates=cand,selected=len(cells),groups=len(witnesses),primes=2*len(witnesses)+len(large),fraction=round(2*len(witnesses)/(2*len(witnesses)+len(large)),9),first=first,broken=[mm[0],alt[0],first[0]],sha256=d.hexdigest())
def report():
 X=[2**14,2**16,2**17+64,2**18+77,2**19+16]
 P=primes(max(X));g=ftable()
 return dict(training=[sample(P,g,x,mode) for x in X[:2] for mode in ['weighted','greedy']],transfer=[sample(P,g,x,mode) for x in X[2:] for mode in ['weighted','greedy']])
if __name__=='__main__':
 r=report()
 if '--verify' in sys.argv:assert json.loads(json.dumps(r))==json.loads(Path(__file__).with_name('table.json').read_text())
 print(json.dumps(r,indent=2))
