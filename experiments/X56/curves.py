"""Replay a five-sum permutation on concrete even centres. Uses pulse.py."""
from fractions import Fraction as Q
import math,json,sys
from pathlib import Path
from collections import Counter,defaultdict
from pulse import sieve,prepare
def benchmark():
    def sum30(t,j=0):
        a=[(k**j)*t**k / (math.factorial(k)*math.factorial(k-1)) for k in range(1,32)]
        return (sum(a[:-1]),sum(a[:-1])+2*a[-1])
    a,b=sum30(Q(1,2)),sum30(Q(1))
    alpha=[8*v*v for v in a]; beta=[v*v for v in b]
    assert 2*sum30(Q(1),1)[1]<Q(2867,1000)*b[0]
    keys={}
    for x,y in ((alpha[0],beta[1]),(alpha[1],beta[0])):
        e=(x-y)/(x+y)
        assert Q(12219840066,10**11)<e<Q(12219840067,10**11)
        lo,hi=Q(6132900954,10**11),Q(6132900955,10**11)
        assert ((1+lo)/(1-lo))**2<x/y<((1+hi)/(1-hi))**2
        assert x*y<Q(29,10)**2
        assert Q(28393029055,10**10)<2*x*y/(x+y)<Q(28393029056,10**10)
        keys=dict(alpha=float(x),beta=float(y),eps=float(e),
                  eps2=(math.sqrt(x/y)-1)/(math.sqrt(x/y)+1),
                  c=float(2*x*y/(x+y)),c2=math.sqrt(x*y))
    return keys
def check(N,sm,count,raw,B,twin):
    lo,hi=N//4+1,N//3
    L=math.log(N)
    n=N; S=twin
    while n>1:
        p=sm[n]
        if p>2: S*=(p-1)/(p-2)
        while n%p==0:n//=p
    W=S*(N/12)/L**2
    H=N**.6
    q=210*math.floor(H/2/210)
    assert H/4<=q<=H/2 and q%2==0
    perm={}; odd=(hi-lo+1)%2
    begin=lo
    if odd:
        u=next(lo+x for x in (0,2,4) if (lo+x)%3==0)
        perm[u]=u+q
        for i in range(u+1,u+q+1):perm[i]=i-1
        for i in range(lo,u,2):perm[i],perm[i+1]=i+1,i
        begin=u+q+1
    for i in range(begin,hi+1,2):perm[i],perm[i+1]=i+1,i
    step=1 if begin%2==1 else -1
    def val(i,j):
        k=count[i]+count[N-j]
        return k,raw[i]*raw[N-j]/L**k
    def weight(i,j):
        k,w=val(i,j)
        return 8*w/2**k/B['alpha'],w/B['beta']
    left,right=[math.fsum(v) for v in zip(*(weight(i,j) for i,j in perm.items()))]
    def err(l,r):return max(abs(l/W-1),abs(r/W-1))
    baseline=err(left,right)
    options=[]
    for i in range(begin+(1-begin%2),hi+1,2):
        for a in (-1,1,2):
            ids=[i,i+a*q]+([i+q] if a==2 else [])
            if min(ids)+min(0,step)<begin or max(ids)+max(0,step)>hi:continue
            if count[i]+count[N-i-a*q]!=3:continue
            cycle=list(zip(ids,ids[1:]+ids[:1]))
            if any(count[u]+count[N-v]==2 for u,v in cycle):continue
            cycle+=[(u+step,v+step) for u,v in cycle]
            dl=dr=0
            for u,v in cycle:
                x,y=weight(u,v);s,t=weight(u,perm[u])
                dl+=x-s; dr+=y-t
            if dl>0: options.append((dl/(abs(dr)+1e-15),dl,dr,cycle))
    selected=[];used=set()
    for _,dl,dr,cycle in sorted(options,reverse=True):
        if any(i in used for i,j in cycle):continue
        if err(left+dl,right+dr)>=err(left,right):continue
        used.update(i for i,j in cycle)
        selected.append([cycle[0][0],(cycle[0][1]-cycle[0][0])//q])
        left+=dl;right+=dr
        perm.update(cycle)
    assert sorted(perm)==sorted(perm.values())==list(range(lo,hi+1))
    sums=Counter(); mass=defaultdict(list)
    for i,j in perm.items():
        sums[i-j]+=1
        k,v=val(i,j); assert k>2
        mass[k].append(v/W)
    assert set(sums)<={1,-1,q,-q,-2*q}
    m={k:math.fsum(v) for k,v in mass.items()}
    assert math.isclose(8*sum(v*2**(-k) for k,v in m.items())/B['alpha'],left/W)
    assert math.isclose(sum(m.values())/B['beta'],right/W)
    return dict(N=N,q=q,odd=odd,candidates=len(options),accepted=len(selected),
                offsets={str(k):v for k,v in sorted(sums.items())},
                baseline=baseline,error=err(left,right),endpoint_ratios=[left/W,right/W],
                C3=m.get(3,0),G=0,first_8=selected[:8],S_cut_100000=S)
if __name__=='__main__':
    B=benchmark()
    centers=[80080,100002,200016,261976,524288,1000002,1501500]
    sm=sieve(max(centers)); count,raw=prepare(max(centers),sm)
    twin=2*math.prod(1-1/(p-1)**2 for p in range(3,100001) if sm[p]==p)
    rows=[check(N,sm,count,raw,B,twin) for N in centers]
    out=dict(ordinary=B,rows=rows)
    path=Path(__file__).with_name('curves.json')
    if '--verify' in sys.argv:assert out==json.loads(path.read_text())
    else:path.write_text(json.dumps(out,indent=2)+'\n')
    print(B)
    for row in rows:
        print(*(row[k] for k in ('N','q','odd','accepted','G','error','endpoint_ratios','offsets')))
