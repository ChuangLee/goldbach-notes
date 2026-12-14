"""Independent arithmetic replay and an additional non-vacuity test.
Do both scaled reports have a physical realization at all, with hits allowed?
"""
from collections import Counter,defaultdict
from itertools import combinations,combinations_with_replacement
from functools import reduce
from operator import xor
import hashlib
from verify import read,save,sample,sums,prime,HERE

DEST={'star':[3,7,0,29,30,27,15,23],'cycle':[28,0,1,14,19,2,7,25]}


def cert():
    out={}
    for name,words in DEST.items():
        assert not any(31==x^y for x,y in combinations(words,2))
        assert all(31^(1<<i) in {a^b for a,b in combinations(words,2)} for i in range(5))
        out[name]={}
        for q in range(1,7):
            good=[a for a in combinations_with_replacement(words,2*q) if sums(a,5)==[2*q]+[q]*5]
            assert all(max(Counter(a).values())<=q for a in good)
            out[name][q]=len(good)
            assert bool(good)==(q>=2)
            if q==3:
                assert len(good)==1
                assert max(Counter(good[0]).values())==(2 if name=='star' else 1)
    return out


def form(src,dst):
    """Independently reconstruct each of the five affine bit polynomials."""
    table=[0]*32
    coeff=[]
    def parity(m,u):
        return bin(m&u).count('1')%2
    for j in range(5):
        fits=[(m,b) for m in range(32) for b in (0,1)
              if all(b^parity(m,u)==(v>>j&1) for u,v in zip(src,dst))]
        assert len(fits)==1
        m,b=fits[0]
        coeff.append([m,b])
        for i in range(32):
            table[i]|=(b^parity(m,i))<<j
    assert len(set(table))==32
    return table,coeff


def all_six(xx,p,table):
    """Dynamic program over physical indices, with two choices at each site."""
    want=(6,3,3,3,3,3)
    memory={(0,)*6:(0,())}
    for v in xx:
        change=sums([table[(v//2)%32]],5)
        for a,(cost,chosen) in list(memory.items()):
            k=tuple(x+y for x,y in zip(a,change))
            if not all(x<=y for x,y in zip(k,want)):
                continue
            new=(cost+p[v],chosen+(v,))
            if k not in memory or memory[k]>new:
                memory[k]=new
    return memory.get(want)


def run(n,world,isp,x,rot,plan,r):
    groups=defaultdict(list)
    for v in x:
        groups[v//plan['tile']].append(v)
    cost=Counter(tiles=len(groups))
    hist=Counter()
    first=None
    hits=[]
    checks=[]
    for i,xx in groups.items():
        live=[(v//2)%32 for v in xx if not isp[v]]
        if len(live)!=8 or len(set(live))!=8:
            continue
        rel=[set(t) for t in combinations(sorted(live),4) if not reduce(xor,t)]
        if len(rel)!=2 or len(rel[0]&rel[1])!=1:
            continue
        cost.update(selected=1,bits=len(xx).bit_length())
        high=[v for v in xx if isp[n-(rot[v] if world=='rotation' else v)]]
        if len(high)!=2:
            continue
        cost.update(two=1,bits=5)
        dx=(high[0]//2^high[1]//2)%32
        if dx in {a^b for a,b in combinations(live,2)}:
            continue
        cost.update(baseline=1)
        if not dx:
            cost.update(zero_xor=1)
            continue
        g=sum(isp[v] for v in high)
        assert g>=1
        assert all(isp[v]==prime(v) and isp[n-v]==prime(n-v) for v in xx)
        hits.append([i,dx,g])
        cost.update(hits=1,pairs=g)
        a,b=rel
        fixed=next(iter(a&b))
        other=next(iter(set(live)-a-b))
        [(l,h)]=[(v,w) for v in a-b for w in b-a if fixed^other^v^w==dx]
        src=[fixed,other,l,*sorted(a-b-{l}),h,*sorted(b-a-{h})]
        views={}
        for name,dst in DEST.items():
            tab,coeff=form(src,dst)
            assert sorted(tab[v] for v in live)==sorted(dst)
            assert sums([tab[(v//2)%32] for v in high],5)==[2,1,1,1,1,1]
            result=all_six(xx,isp,tab)
            if result:
                cnt,chosen=result
                assert len(set(chosen))==6
                assert sums([tab[(v//2)%32] for v in chosen],5)==[6,3,3,3,3,3]
                assert sum(isp[v] for v in chosen)==cnt
            views[name]=dict(affine=coeff,physical=result)
        assert views['cycle']['physical'][0]==0
        price=views['star']['physical']
        assert not price or price[0]>=1
        hist[str(price[0]) if price else 'absent']+=1
        checks.append([n,i,dx,price[0] if price else None,views['cycle']['physical'][0]])
        if price and not first:
            first=dict(n=n,tile=i,sites=xx,lower=[isp[v] for v in xx],upper=high,dx=dx,recodings=views)
    assert hits==r['hits'] and all(cost[k]==v for k,v in r['stats'].items())
    return hist,first,checks


def check():
    plan,data=read('twins-plan'),read('twins')
    assert hashlib.sha256((HERE/'twins-plan.json').read_bytes()).hexdigest()==data['plan']
    grid=[(1<<p)+a for p in plan['bases'] for a in plan['offsets']]
    arms=['real','rotation']
    amount={k:Counter() for k in arms}
    live={k:[] for k in arms}
    checked={k:[] for k in arms}
    examples={}
    for j,n in enumerate(grid):
        isp,x,rot=sample(n,plan['k'])
        for k in arms:
            r=data[k]['runs'][j]
            assert r['n']==n
            price,rep,checks=run(n,k,isp,x,rot,plan,r)
            checked[k].extend(checks)
            amount[k].update(price)
            if rep:
                live[k].append(n)
                examples.setdefault(k,rep)
    for k in arms:
        assert sum(amount[k].values())==data[k]['total']['hits']
    print(amount,{k:len(v) for k,v in live.items()},flush=True)
    return dict(prices=amount,valid_sums=live,examples=examples,counts=cert(),
                fields=['N','tile','xor','star.min','cycle.min'],checks=checked)


if __name__=='__main__':
    if not __debug__:
        raise SystemExit('enable assertions')
    save('twins-check',check())
