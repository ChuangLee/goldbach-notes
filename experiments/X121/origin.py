"""Prescribe hot and cold *relative* positions of one artificial table.
Read a common template, including its ordinary integer distances. No cyclic wrap.
"""
from math import exp,gcd,isqrt,log,prod
from collections import Counter
from pathlib import Path
from hashlib import sha256
import json

HERE=Path(__file__).resolve().parent
plan=json.loads((HERE/"origin-plan.json").read_text())


def primes(n):
    p=bytearray(b"\1")*(n+1)
    p[:2]=bytes(2)
    for j in range(2,isqrt(n)+1):
        if p[j]:
            p[j*j::j]=bytes((n-j*j)//j+1)
    return p


def digest(row):
    return sha256(json.dumps(row,separators=(",",":")).encode()).hexdigest()


def locate(B,N,qs,ps,shifts=(0,)):
    m=len(B)
    lo=min(B)
    T=sorted(b-lo for b in B)
    # The three-point counts for patterns (0,j,diameter) are exactly 1_{j in T}.
    # The original absolute minimum occurs only in the audit.
    holes={}
    second=[]
    for q in qs:
        counts=Counter(a%q for a in T)
        holes[q]=[t for t in range(q) if (-t)%q not in counts]
        energy=sum(v*v for v in counts.values())
        assert holes[q]
        if (q-2)*energy < m*m:
            assert len(holes[q])==1
            second.append(q)
    # Candidate minima must fit *anywhere* in the full public right window.
    positions=range(N//2+1,(2*N+2)//3-T[-1])
    for q in qs:
        allowed=set(holes[q])
        positions=[a for a in positions if a%q in allowed]
    assert all(lo+d in positions for d in shifts)
    # A single extra absolute statistic, chosen only after seeing the candidate list.
    q=next(q for q in range(max(2,len(positions)),N) if ps[q] and m%q
           and len({a%q for a in positions})==len(positions))
    ans={ (sum(T)+m*a)%q:a for a in positions }
    logbook=[]
    for d in shifts:
        val=sum(b+d for b in B)%q
        y=ans[val]
        assert y==lo+d
        assert all((v+y)%t and (v+y)>N//2 and 3*(v+y)<2*N for t in qs for v in T)
        pairs=sum(ps[N-y-v] for v in T)
        assert pairs==sum(ps[N-b-d] for b in B)
        logbook.append([val,y,pairs])
    return dict(size=m,template=digest(T),span=T[-1],count=len(positions),
                first=positions[:6],last=positions[-1],digest=digest(positions),
                missing=[len(holes[q]) for q in qs],second=second,
                second_product=prod(second),pin=prod(second)>N,
                absolute_mod=q,audit=logbook)


def trial(N,r,theta,w,ps):
    L=log(N)
    z=int(exp(L**theta))
    qs=[q for q in range(2,z+1) if ps[q]]
    offsets=[i*w for i in range(r)]
    word=plan["prescribed"]["r"+str(r)]
    I=range((7*N+11)//12,(5*N)//8+1)
    assert 3*(I[-1]+offsets[-1])<2*N
    units=[j for j in range(w) if gcd(j,w)==1]
    quota=int(len(I)/(len(units)*L))
    targets=[int(len(I)/(L*L))*v for v in word]
    true=locate([a for a in I if ps[a]],N,qs,ps)
    out=dict(N=N,views=r,theta=theta,W=w,Z=z,primes=qs,targets=targets,
             total=len(units)*quota,each_unit=quota,real=true)
    pools={j:[[] for _ in range(r+1)] for j in units}
    for j in units:
        for x in range(I.start+(j-I.start)%w,I.stop,w):
            if any((x+h)%q==0 for h in offsets for q in qs):
                continue
            hot=[i for i,h in enumerate(offsets) if ps[N-x-h]]
            if len(hot)<2:
                pools[j][hot[0] if hot else -1].append(x)
    out["supply"]=[sum(len(v[i]) for v in pools.values()) for i in range(r+1)]
    left=targets[:]
    B=[]
    used=Counter()
    def take(j,i,k):
        k=min(k,len(pools[j][i]),left[i],quota-used[j])
        if k:
            B.extend(pools[j][i][:k])
            del pools[j][i][:k]
            used[j]+=k
            left[i]-=k
    for j in units:
        for i in range(r):
            take(j,i,max(0,quota-used[j]-len(pools[j][-1])))
        if used[j]+len(pools[j][-1])<quota:
            out["failure"]=dict(unit=j,short=quota-used[j]-len(pools[j][-1]),unplaced=left)
            return out
    for i in range(r):
        for j in units:
            take(j,i,left[i])
    if any(left):
        out["failure"]=dict(unplaced=left)
        return out
    for j in units:
        B+=pools[j][-1][:quota-used[j]]
    assert len(set(B))==out["total"]==len(B)
    for d in offsets:
        assert Counter((b+d)%w for b in B)==Counter({j:quota for j in units})
    result=locate(B,N,qs,ps,offsets)
    for d in offsets:
        shifted=sorted(b+d for b in B)
        assert digest([x-shifted[0] for x in shifted])==result['template']
    assert [a[2] for a in result["audit"]]==targets
    assert not result['pin']
    out['model']=result
    return out


def run():
    data=[]
    for n in plan['seen']+plan['fresh']:
        p=primes(n)
        for r,t,w in plan['settings']:
            data.append(trial(n,r,t,w,p))
    return data


if __name__=='__main__':
    print(json.dumps(run(),separators=(",",":")))
