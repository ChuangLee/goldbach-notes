"""Generate switches preserving all target classes split by x mod M. Standard library."""
from collections import defaultdict
from hashlib import sha256
from math import isqrt
from pathlib import Path
import argparse
import json

CASES = ((1600,2400),(10000,15000),(65536,98304),(100000,158122),
         (250000,390000),(110751,169980),(212131,330330))
MODULI = (2,4,8,16,32)
WITNESS = (250000,390000,32)


def prime_factors_table(X):
    f = list(range(X+1))
    for p in range(2,isqrt(X)+1):
        if f[p] == p:
            for x in range(p*p,X+1,p):
                if f[x] == x:
                    f[x] = p
    return f


def factors(n,f):
    out=[]
    while n>1:
        out.append(f[n])
        n//=f[n]
    return tuple(out)


def groups(X,N,f):
    U=isqrt(X)
    gold=[]
    supply={'real':[], 'P2':[]}
    heads={2:[],3:[]}
    full=0
    for x in range((X//2+1)|1, X+1,2):
        p=N-x
        if not X<2*p<=2*X:
            continue
        real=f[p]==p
        if real:
            full+=1
        else:
            r=f[p]
            if not (r**12>X and r<p//r and f[p//r]==p//r):
                continue
        fs=factors(x,f)
        if len(fs)==2 and fs[0]<=U<fs[1]:
            supply['real' if real else 'P2'].append((x,fs[0]))
        elif real and len(fs)==1:
            gold.append(x)
        elif real and len(fs) in (2,3) and len(set(fs))==len(fs):
            if fs[-1]<=U and fs[0]*fs[1]>U:
                heads[len(fs)].append((x,fs))
    return full,gold,heads,supply


def greed(gold,heads,supply,M):
    slots=defaultdict(list)
    stock=defaultdict(list)
    for x in gold:
        slots[x%M].append(x)
    for y,a in supply:
        stock[y%M,a].append(y)
    odd_bins=sum(len(t)%2 for t in slots.values())
    events=[]
    for k in (3,2):
        for x,fs in heads[k]:
            b=x%M
            if len(slots[b])<k-1 or not all(stock[b,a] for a in fs):
                continue
            old=[x]+slots[b][1-k:]
            del slots[b][1-k:]
            new=[stock[b,a].pop() for a in fs]
            events.append([old,new])
    return sorted(events,key=lambda e:(e[0][0]%M,-len(e[0]),e[0][0])),odd_bins


def terms(X,N,M,events,f):
    """Evaluate the target classes by enumerating divisors of each physical row."""
    U=isqrt(X)
    used=set()
    hist=[defaultdict(int),defaultdict(int)]
    prime_loss=0
    for old,new in events:
        assert len(old)==len(new) and len({x%M for x in old+new})==1
        assert not used.intersection(old+new)
        assert len(set(old+new))==2*len(old)
        used.update(old+new)
        for i,rows in enumerate((old,new)):
            for x in rows:
                prime_loss+=(1-2*i)*(f[x]==x)
                divs={1}
                for a in factors(x,f):
                    divs|={a*d for d in divs if a*d<=U}
                for d in divs:
                    hist[i][d,x%M]+=1
    assert hist[0]==hist[1]
    compact=sorted((d,b,n) for (d,b),n in hist[0].items())
    digest=sha256(json.dumps(compact,separators=(',',':')).encode()).hexdigest()
    return dict(swallowed=prime_loss, changed=len(used)//2, triples=sum(len(e[0])==3 for e in events),
                pairs=sum(len(e[0])==2 for e in events), nonzero_cells=len(compact),
                digest=digest, first=events[0] if events else None)


def run(X,N):
    f=prime_factors_table(X)
    full,gold,heads,supply=groups(X,N,f)
    summary=dict(X=X,N=N,full=full,G=len(gold),tests=[])
    records=[]
    for M in MODULI:
        for mode in ('real','P2'):
            events,odd=greed(gold,heads,supply[mode],M)
            result=terms(X,N,M,events,f)
            summary['tests'].append(dict(M=M,mode=mode,odd_buckets=odd,**result))
            if (X,N,M)==WITNESS:
                records.append(dict(X=X,N=N,M=M,mode=mode,G=len(gold),events=events,**result))
    return summary,records


if __name__=='__main__':
    pa=argparse.ArgumentParser()
    pa.add_argument('--witness',type=Path)
    args=pa.parse_args()
    outputs=[run(*a) for a in CASES]
    if args.witness:
        args.witness.write_text(json.dumps([record for _,records in outputs for record in records],
                                            separators=(',',':'))+'\n')
    print(json.dumps([r for r,_ in outputs],indent=2))
