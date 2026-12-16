"""K=6 真实组搜索。验证只需 cycle.py 和保存的 Pratt 证书。"""
from cycle import *
import time
clock=time.monotonic
t0=clock()
def info(*a):
    print('%.1fs'%(clock()-t0),*a,flush=True)
def primes(z):
    a=bytearray(b'\1')*(z+1)
    for p in range(2,math.isqrt(z)+1):
        if a[p]:
            a[p*p::p]=b'\0'*((z-p*p)//p+1)
    return [p for p in range(3,z+1) if a[p]]
ALL=primes(31000)
N=math.prod(p for p in SMALL if p<=83)
X=5*N//8
b=827
U=nthroot(pow(X,b),1000)
Q=nthroot(82*X//100,6)
S='123456'
rng=random.Random(65)
labels={}
seen=set()
def perms(left):
    return permutations(''.join(x for x in S if x not in left))
def current(u):
    return [math.prod(labels[v] for v in r) for r in perms(u) if all(v in labels for v in r)]
stats=Counter()
def select(u,n):
    k=len(u)
    y=Q**k
    span=(y//100 if k==1 else 55*y//1000)
    needs=current(u)
    rng.shuffle(needs)
    m=len(needs)
    c=[]
    if m<=2:
        for _ in range(n*30000):
            v=rng.randint(y-span,y+span)|1
            stats[m]+=1
            if v not in seen and probable(v) and all(probable(N-v*z) for z in needs):
                seen.add(v);c.append(v)
                if len(c)>=n: break
        return c
    limit=1400 if m==3 else 3500 if m==4 else 8000 if m<=5 else 27000
    residues=[]
    for p in ALL:
        if p>limit:break
        bad={0}
        if N%p:
            bad.update(N*pow(z,-1,p)%p for z in needs if z%p)
        residues.append((p,[v*((p+1)//2)%p for v in bad]))
    total=span
    if k>=3:total=min(total,1000000000)
    start=(rng.randrange(y-span,y+span-2*total) if span>total else y-span)|1
    size=min(total,[0,0,0,40000,150000,1000000,1500000,2500000][m])
    for j in range(0,total,size):
        w=start+2*j
        d=min(size,total-j)
        a=bytearray(b'\1')*d
        for p,bad in residues:
            t=(w+p)//2
            for r in bad:
                z=(r-t)%p
                if z<d:a[z::p]=b'\0'*((d-z-1)//p+1)
        i=a.find(b'\1')
        while i>=0:
            v=w+2*i
            stats[m]+=1
            if v not in seen and probable(v) and all(probable(N-v*z) for z in needs):
                seen.add(v);c.append(v)
                if len(c)>=n:return c
            i=a.find(b'\1',i+1)
        if m>=7 and j and j%(size*80)==0: info('search',u,j,len(c))
    return c

def schedule():
    for j in range(5):
        yield [''.join(sorted(u)) for u in [('6',S[j]),(S[(j+1)%5],S[(j-1)%5]),(S[(j+2)%5],S[(j-2)%5])]]
def triple(index,ts):
    xs,ys,zs=[select(t,40) for t in ts]
    info('stage',index,ts,len(xs),len(ys),len(zs))
    def rest(i,j):
        return math.prod(labels[v] for v in S if v not in ts[i]+ts[j])
    a,b,c=rest(0,1),rest(0,2),rest(1,2)
    ycompat={y:[z for z in zs if probable(N-y*z*c)] for y in ys}
    for x in xs:
        zcompat={z for z in zs if probable(N-x*z*b)}
        for y in ys:
            if not probable(N-x*y*a):continue
            for z in ycompat[y]:
                if z in zcompat and probable(N-x*y*z):
                    labels.update(zip(ts,(x,y,z)))
                    return True
    return False
def save():
    return dict(k=6,seed=65,N=N,X=X,U=U,b1000=827,Q=Q,
                labels=dict(sorted(labels.items())),proposals=dict(sorted(stats.items())))
def run():
    info('N X Q U',N,X,Q,U)
    for u in S:labels[u]=select(u,1)[0]
    info(labels)
    for index,ts in enumerate(schedule()):
        assert triple(index,ts)
        (ROOT/'six-partial.json').write_text(json.dumps(save(),indent=2)+'\n')
    for size in range(3,7):
        for u in sorted({u for row in permutations(S) for u in row if len(u)==size}):
            results=select(u,1)
            if not results:
                info('missing',u)
                return
            labels[u]=results[0]
        info('done',size,len(labels),stats)
        (ROOT/'six-partial.json').write_text(json.dumps(save(),indent=2)+'\n')
    record=save()
    (ROOT/'six.json').write_text(json.dumps(record,indent=2)+'\n')
    info('done',len(labels))
if __name__=='__main__':run()
