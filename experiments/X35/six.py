"""A bad first commitment in a child is necessary for a bad parent.

Compute all small optima again with unrestricted queries. The only commitment
data kept are the labels of jobs from which free optimality can still be reached.
Normalize a hypothetical failure by a blocked child, never by a favorite tree.
"""
from collections import Counter
from functools import lru_cache
from itertools import permutations
import numpy as np

from public import read,emit


def subwords(v,n):
    for i in range(n):
        z=[j for j in range(1<<n) if not (j>>i&1)]
        yield tuple(sum(((v>>(t+b))&1)<<j for j,t in enumerate(z)) for b in (0,1<<i))


def can(f,g,h,k):
    # bit order a,b,meet,join
    return int(f!=h)|int(g!=k)<<1|int((f&g)!=(h&k))<<2|int((f|g)!=(h|k))<<3


def initial():
    old=[0,1]
    prices=np.zeros((2,2),dtype=np.int16)
    disabled={}
    hist={}
    ref=read('pairs')
    for n in range(1,6):
        loc={v:i for i,v in enumerate(old)}
        width=1<<(n-1)
        values=[a|b<<width for a in old for b in old if a&b==a]
        d=len(values)
        mask=(1<<(1<<n))-1
        # Cross-check order-independent membership by checking every cofactor.
        split={v:list(subwords(v,n)) for v in values}
        assert len(set(values))==d==ref[str(n)]['functions']
        assert all(a&b==a and a in loc and b in loc for rows in split.values() for a,b in rows)
        u=np.array([split[z] for z in values],dtype=np.int64)
        ranks=np.array([[(loc[a],loc[b]) for a,b in split[z]] for z in values],dtype=np.int32)
        mat=np.zeros((d,d),dtype=np.int16) if n<=4 else None
        freq=Counter()
        for i in range(0,d,96):
            rows=slice(i,i+96)
            if n<=4:
                cols=slice(0,d)
            else:
                cols=slice(i,d)
            shape=len(values[rows]),len(values[cols])
            cost=np.full(shape,1000,dtype=np.int16)
            good=np.zeros(shape,dtype=np.uint8)
            for j in range(n):
                x=ranks[rows,j,0,None]
                y=ranks[rows,j,1,None]
                p=ranks[cols,j,0]
                q=ranks[cols,j,1]
                low,high=u[rows,j,0,None],u[rows,j,1,None]
                a,b=u[cols,j,0],u[cols,j,1]
                val=prices[x,p]+prices[y,q]+(1<<n)
                act=(x!=y).astype(np.uint8)+2*(p!=q).astype(np.uint8)
                act+=4*((low&a)!=(high&b)).astype(np.uint8)
                act+=8*((low|a)!=(high|b)).astype(np.uint8)
                # A coordinate useless for the output is strictly dominated:
                # either child omits that address at identical value.
                good[val<cost]=0
                np.minimum(cost,val,out=cost)
                good|=act*(val==cost)
            f=np.asarray(values[rows],dtype=np.int64)[:,None]
            g=np.asarray(values[cols],dtype=np.int64)
            if mat is not None:
                cost[((f==0)|(f==mask))&((g==0)|(g==mask))]=0
                mat[rows,cols]=cost
            # An already finished question releases control automatically.
            for bit,t in enumerate((f,g,f&g,f|g)):
                good|=(((t==0)|(t==mask)).astype(np.uint8)<<bit)
            if n<=4:
                assert np.all(good==15)
            keep=(np.arange(d)[rows,None]<np.arange(d)[cols])&(f!=0)&(g!=mask)
            freq.update({k:int(v) for k,v in enumerate(np.bincount(good[keep])) if v})
            for a,b in zip(*np.nonzero(keep&(good!=15))):
                x,y,t=int(f[a,0]),int(g[b]),int(good[a,b])
                assert n==5 and t in (5,10,13,14)
                # Always orient a good, b blocked.
                if t&1:
                    disabled[x,y]=t
                else:
                    disabled[y,x]=t^3
        assert sorted(freq.items())==[tuple(x) for x in ref[str(n)]['hist']]
        hist[str(n)]=[list(k) for k in sorted(freq.items())]
        if mat is not None:
            prices=mat
        old=values
        print(n,d,sum(freq.values()),len(disabled),flush=True)
    assert len(disabled)==7320
    return values,split,loc,prices,disabled,hist


def permute(v,mapping):
    out=0
    while v:
        b=v&-v
        out|=1<<mapping[b.bit_length()-1]
        v-=b
    return out


def orbits(bad):
    images=[]
    for perm in permutations(range(5)):
        images.append([sum(1<<perm[j] for j in range(5) if i>>j&1) for i in range(32)])
    todo=set(bad)
    while todo:
        f,g=min(todo)
        orbit={(permute(f,t),permute(g,t)) for t in images}
        assert orbit<=todo and all(bad[z]==bad[f,g] for z in orbit)
        yield f,g,len(orbit)
        todo-=orbit


def sweep():
    values,child,loc,cost,bad,hist=initial()
    price_table=cost.tolist()
    @lru_cache(100000)
    def price(f,g):
        if f in (0,0xffffffff) and g in (0,0xffffffff):
            return 0
        return 32+min(price_table[loc[a]][loc[b]]+price_table[loc[c]][loc[d]]
                      for (a,c),(b,d) in zip(child[f],child[g]))

    def eligible(f,g):
        if (f,g) in bad:
            return bad[f,g]
        if (g,f) in bad:
            return bad[g,f]^3
        return 15

    def probe(f,g,h,k):
        return price(f,g)+price(h,k)+64,eligible(f,g)&eligible(h,k)&can(f,g,h,k)

    def classify(f,g,h,k):
        first,live=probe(f,g,h,k)
        if live&3:
            return 'licensed',None
        opts=[]
        for (a,b),(c,d),(e,l),(r,s) in zip(child[f],child[g],child[h],child[k]):
            v,t=probe(a|e<<16,c|r<<16,b|l<<16,d|s<<16)
            if v<first:
                return 'cheaper',None
            opts.append([v,t])
            if v==first:
                live|=t
        if live&3:
            return 'other',None
        data=dict(f=f|h<<32,g=g|k<<32,free=first,heads=live,
                  probes=opts+[list(probe(f,g,h,k))])
        return 'expanded' if live==0 else 'raw',data

    counts=Counter()
    hit={}
    hard=[]
    rows=[]
    for f,g,size in orbits(bad):
        here=Counter()
        # If only b changes, all upper b's are possible. If both change,
        # the upper child must block a. Reverse the orientation of a bad pair.
        def choices():
            for k in values:
                if k!=g and k&g==g:
                    yield f,k
            for k,h in bad:
                if h!=f and k!=g and h&f==f and k&g==g:
                    yield h,k
        for h,k in choices():
            name,w=classify(f,g,h,k)
            here[name]+=1
            if w is not None:
                hit.setdefault(w['heads'],w)
                if w['heads']==0:
                    hard.append(w)
        counts.update(here)
        rows.append([f,g,size,dict(here)])
    print(len(rows),counts,'witnesses',list(hit),flush=True)
    return dict(hist=hist,children=rows,counts=counts,examples=list(hit.values()),hard=hard)


if __name__=='__main__':
    emit('six',sweep())
