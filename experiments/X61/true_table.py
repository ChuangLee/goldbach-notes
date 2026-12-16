"""Replay six-row switches on actual N-p labels and conditional shifts."""
from bisect import bisect_right
from collections import Counter
from hashlib import sha256
from math import log,prod
from pathlib import Path
import json,random,sys
from table import primes,sub,ftable,check

def boxes(X,N,P,isprime,g,m,mode,rot):
 u=int(X**.501)
 while (u+1)**1000<=X**501:u+=1
 while u**1000>X**501:u-=1
 a0=67*X//100;b0=(98*X-1)//100
 out=[];total=0;rows=0;head=None;failure=None;digest=sha256();allrows=set();true_hits=0
 for binid in range(m):
  rng=random.Random(X+N+binid+1701)
  a=a0+(b0-a0)*binid//m;b=a0+(b0-a0)*(binid+1)//m
  def source(n):
   if rot:
    n=n+210 if n+210<=b else a+1+(n-a-1)%210
   return isprime[N-n]
  raw=sum(source(n) for n in range(a+1,b+1));rows+=raw
  supplies=[p for p in sub(P,a,b) if source(p)]
  init=len(supplies);total+=init
  short=P[:bisect_right(P,b//u)]
  spare={p:[q for q in sub(P,max(u,a//p),b//p) if source(p*q)] for p in short}
  edges=[];cand=0
  for i,p in enumerate(short):
   for j in range(i+1,len(short)):
    q=short[j];d=p*q
    if d<=u or d*short[-1]<=a:continue
    if d*q>b:break
    for r in sub(short,max(q,a//d),b//d):
     if not source(d*r):continue
     cand+=1
     if mode=='weighted':
      x,y,z=(log(t)/log(d*r) for t in (p,q,r))
      if rng.random()>=x*y*z*g.get((int(x*1980),int(y*1980),int(z*1980)),0):continue
     edges.append((p,q,r))
  rng.shuffle(edges);used=0
  for p,q,r in edges:
   if len(supplies)<2:break
   if not (spare[p] and spare[q] and spare[r]):continue
   six=(p,q,r,spare[p].pop(),spare[q].pop(),spare[r].pop(),supplies.pop(),supplies.pop())
   pos,neg=check(six,X,u)
   assert all(a<n<=b and source(n) for n in pos+neg)
   assert not allrows.intersection(pos+neg)
   allrows.update(pos+neg);used+=1
   true_hits+=sum(isprime[N-n] for n in pos+neg)
   digest.update((str((binid,six))+'\n').encode())
   if head is None:
    head={'factors':six,'positive':pos,'negative':neg,'p_source':[N-n for n in pos+neg]}
    failure={'divisor':p*q,'positive':sum(n%(p*q)==0 for n in pos),'negative':sum(n%(p*q)==0 for n in neg)}
    assert failure['divisor']>u and failure['positive']==1 and not failure['negative']
  out.append([a,b,init,cand,len(edges),used])
 achieved=2*sum(q[-1] for q in out)
 if not rot:assert true_hits==3*achieved
 return dict(X=X,N=N,U=u,m=m,mode=mode,rot=rot,all_source=rows,all_pairs=total,used_pairs=achieved,fraction=round(achieved/total,8),true_hits=true_hits,first=head,above_cut=failure,sha256=digest.hexdigest(),bins=out)
def report():
 cases=[(65536,102400,1),(131072,202000,1),(262144,405400,1),(524288,807600,2),(1048576,1615460,3)]
 P=primes(max(n for x,n,m in cases));ok=bytearray(P[-1]+1)
 for p in P:ok[p]=1
 g=ftable();results=[]
 for x,n,m in cases:
  for mode in ['weighted','greedy']:
   pair=[]
   for r in (0,1):
    t=boxes(x,n,P,ok,g,m,mode,r);pair.append(t);results.append(t)
   assert pair[0]['all_source']==pair[1]['all_source']
 return dict(training=results[:8],transfer=results[8:])
if __name__=='__main__':
 r=report()
 if '--verify' in sys.argv:assert json.loads(json.dumps(r))==json.loads(Path(__file__).with_name('true_table.json').read_text())
 print(json.dumps(r,indent=2))
