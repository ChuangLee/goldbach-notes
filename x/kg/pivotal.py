"""Exact memory for future additions and a bounded number of erasures.

The input is an OR of ANDs with independent optional addresses. A positive
output means a whole support is available. An erase is charged even when the
bit was zero. No assumption about likelihoods or usefulness of a proof is made.
"""
from bisect import bisect_left
from collections import Counter,defaultdict
from functools import cached_property
from math import prod

import delta
import logic


_popcount=getattr(int,'bit_count',lambda v:bin(v).count('1'))


def components(routes):
    groups=[]
    for path in routes:
        touched=[g for g in groups if path&g]
        groups=[g for g in groups if not path&g]+[path.union(*touched)]
    return sorted(groups,key=lambda s:(len(s),sorted(s)))


class Block:
    def __init__(self,atoms,paths):
        self.atoms=frozenset(atoms)
        self.paths=[r for r in paths if r<=self.atoms]
        self.cuts=delta.blocker(self.paths,limit=250000)
        self.contains={x:[c for c in self.cuts if x in c] for x in self.atoms}
        if any(not c for c in self.contains.values()):
            raise ValueError('inactive address')

    def cheapest(self,a,must=None):
        options=self.cuts if must is None else self.contains[must]
        return min(options,key=lambda c:len(a&c))

    @cached_property
    def cells(self):
        """Histogram of (price to fail, extra price to expose every absent bit).
        At budget r, the union of cuts costing <=r is the set of exposed bits.
        """
        n=len(self.atoms)
        if n>21 or (1<<n)*len(self.cuts)>150_000_000:
            raise ValueError('component too large for exact counting')
        order={x:1<<i for i,x in enumerate(sorted(self.atoms))}
        cuts=[sum(order[x] for x in h) for h in self.cuts]
        groups=defaultdict(list)
        keys=[]
        full=(1<<n)-1
        for mask in range(full+1):
            by=[0]*(n+1)
            for h in cuts:
                by[_popcount(mask&h)]|=h
            d=next(i for i,s in enumerate(by) if s)
            cover=mask
            for r in range(d,n+1):
                cover|=by[r]
                if cover==full:
                    break
            groups[d,r-d].append(mask)
            keys.append((d,r-d))
        return sorted(self.atoms),dict(sorted(groups.items())),keys

    def table(self):
        return {s:len(v) for s,v in self.cells[1].items()}


def merge(a,b):
    return a[0]+b[0],max(a[1],b[1])


def multiply(first,last):
    out=Counter()
    for a,v in first.items():
        for b,w in last.items():
            out[merge(a,b)]+=v*w
    return out


def families(groups):
    """One address type for the entire menu, before any minimization."""
    types=set()
    result=[]
    for paths in groups:
        if not isinstance(paths,(list,tuple)) or any(not isinstance(p,(list,tuple,set,frozenset)) for p in paths):
            raise ValueError('expected a finite family of supports')
        types.update(type(x) for p in paths for x in p)
        if len(types)>1 or not types<={int,str} or any(x=='' for p in paths for x in p):
            raise ValueError('use all integer or all string addresses')
        result.append(logic.minimal(paths))
    return result


def state(values,atoms):
    if not isinstance(values,(list,tuple,set,frozenset)) or any(type(x) not in (int,str) for x in values):
        raise ValueError('expected a set or sequence of addresses')
    a=frozenset(values)
    if not a<=atoms:
        raise ValueError('outside active support '+str(sorted(a-atoms,key=str)))
    return a


class Memory:
    def __init__(self,paths):
        self.paths,=families([paths])
        self.atoms=frozenset().union(*self.paths)
        self.parts=[Block(g,self.paths) for g in components(self.paths) if g]
        self.cap=sum(min(map(len,c.cuts)) for c in self.parts)

    def state(self,values):
        return state(values,self.atoms)

    def truth(self,values):
        s=self.state(values)
        return any(p<=s for p in self.paths)

    def prices(self,values):
        """Price of noticing one extra atom; absent atoms only."""
        a=self.state(values)
        local=[len(b.cheapest(a)&a) for b in self.parts]
        d=sum(local)
        return {x:d-l+len(b.cheapest(a,x)&a) for b,l in zip(self.parts,local)
                for x in sorted(b.atoms-a)}

    def close(self,values,t):
        if type(t) is not int or t<0:
            raise ValueError('expected nonnegative erasure budget')
        a=self.state(values)
        return a.union(x for x,r in self.prices(a).items() if r>t)

    def witness(self,left,right):
        """One minimum-paid common continuation distinguishing the two inputs."""
        a,b=self.state(left),self.state(right)
        if a==b:
            return None
        pa,pb=self.prices(a),self.prices(b)
        cost,rev,x=min([(pb[x],0,x) for x in a-b]+[(pa[x],1,x) for x in b-a])
        if rev:
            a,b=b,a
        h=frozenset().union(*(c.cheapest(b,x if x in c.atoms else None) for c in self.parts))
        erase=b&h
        p=min((s for s in self.paths if s&h=={x}),key=lambda s:(len(s-a),sorted(s)))
        add=p-a
        if len(erase)!=cost or not self.truth((a-erase)|add) or self.truth((b-erase)|add):
            raise ValueError('invalid continuation')
        return dict(price=cost,wins=rev,pivot=x,cut=sorted(h),support=sorted(p),
                    erase=sorted(erase),add=sorted(add))

    def count(self):
        """Count equivalence classes over all initial bit vectors for every budget.
        Each class has one maximum. Count the fixed points of close instead of
        multiplying the automata. The all-ones vector is fixed even at cost zero.
        """
        parts=[]
        for block in self.parts:
            local=block.table()
            parts.append(dict(atoms=sorted(block.atoms),supports=len(block.paths),cuts=len(block.cuts),
                              profile=[[d,r,v] for (d,r),v in sorted(local.items())]))
        result=[]
        for t in range(len(self.atoms)+1):
            classes=self.size(t)
            result.append([t,classes,(classes-1).bit_length()])
            if classes==1<<len(self.atoms):
                break
        if classes!=1<<len(self.atoms):
            raise ValueError('incomplete memory spectrum')
        return dict(bits=len(self.atoms),paths=len(self.paths),factors=len(self.parts),
                    assignments=1<<len(self.atoms),cuts=prod(len(c.cuts) for c in self.parts)
                    if self.atoms else int(not self.paths),levels=result,components=parts)

    @cached_property
    def suffix(self):
        tail=[{(0,0):1}]
        for b in reversed(self.parts):
            tail.append(multiply(b.table(),tail[-1]))
        return tail[::-1]

    def completions(self,i,prefix,t):
        return sum(v for key,v in self.suffix[i].items() if sum(merge(prefix,key))<=t)

    def size(self,t):
        if type(t) is not int or t<0:
            raise ValueError('expected nonnegative erasure budget')
        return self.completions(0,(0,0),t)+int(t<self.cap)

    def rank(self,values,t):
        """Lexicographic enumerative code on closed sets, one block at a time."""
        a=self.close(values,t)
        if a==self.atoms and t<self.cap:
            return self.size(t)-1
        prefix=(0,0)
        rank=0
        for i,b in enumerate(self.parts):
            atoms,groups,keys=b.cells
            mask=sum(1<<j for j,x in enumerate(atoms) if x in a)
            for key,items in groups.items():
                h=merge(prefix,key)
                n=self.completions(i+1,h,t)
                if key==keys[mask]:
                    if not n:
                        raise ValueError('unreachable code')
                    rank+=bisect_left(items,mask)*n
                    prefix=h
                    break
                rank+=len(items)*n
        return rank

    def unrank(self,index,t):
        if type(index) is not int or not 0<=index<self.size(t):
            raise ValueError('invalid state code')
        if t<self.cap and index==self.size(t)-1:
            return self.atoms
        prefix=(0,0)
        a=set()
        for i,b in enumerate(self.parts):
            atoms,groups,_=b.cells
            for key,items in groups.items():
                h=merge(prefix,key)
                n=self.completions(i+1,h,t)
                if index>=len(items)*n:
                    index-=len(items)*n
                    continue
                j,index=divmod(index,n)
                a.update(x for j1,x in enumerate(atoms) if items[j]>>j1&1)
                prefix=h
                break
            else:
                raise ValueError('unassigned code')
        return frozenset(a)

    def pack(self,values,t):
        from terms import digest
        size=self.size(t)
        width=(size-1).bit_length()
        value=self.rank(values,t)
        return dict(key=digest([sorted(p) for p in self.paths]),t=t,
                    bits=format(value,'0'+str(width)+'b') if width else '')

    def unpack(self,packet):
        from terms import digest
        if not isinstance(packet,dict) or not {'key','bits','t'}<=packet.keys():
            raise ValueError('expected a packet with a budget')
        if packet['key']!=digest([sorted(p) for p in self.paths]):
            raise ValueError('different supports')
        w=packet['bits']
        if (not isinstance(w,str) or set(w)-set('01') or
                len(w)!=(self.size(packet['t'])-1).bit_length()):
            raise ValueError('invalid binary payload')
        return self.unrank(int(w or '0',2),packet['t'])

    def step(self,packet,operation):
        """Consume the code alone. Never read the historical subset on an update."""
        state=self.unpack(packet)
        t=packet['t']
        if not isinstance(operation,(list,tuple)) or len(operation)!=2:
            raise ValueError('expected a pair [add|erase,address]')
        op,x=operation
        if type(x) not in (int,str) or x not in self.atoms:
            raise ValueError('unknown action address')
        if op=='add':
            return self.pack(state|{x},t)
        if op=='erase' and t>0:
            return self.pack(state-{x},t-1)
        raise ValueError('unknown operation or insufficient erasure budget')


def checked_context(ctx,goal):
    paths=ctx.missing(goal)
    atoms=frozenset().union(*paths)
    if ctx.conflicts or not ctx.feasible(atoms):
        raise ValueError('joint conflicts in the optional premise alphabet')
    return [sorted(p) for p in paths]


def solve(paths,request):
    m=Memory(paths)
    if request is None:
        return m.count()
    if isinstance(request,dict) and ('start' in request or 'packet' in request):
        if 'start' in request and 'packet' in request:
            raise ValueError('provide a starting set or an encoded packet')
        packet=(m.pack(request['start'],request.get('t',0)) if 'start' in request
                else request['packet'])
        run=[dict(packet=packet,answer=m.truth(m.unpack(packet)))]
        if 't' in request and (type(request['t']) is not int or request['t']!=packet['t']):
            raise ValueError('different continuation budget')
        for op in request.get('ops',[]):
            packet=m.step(packet,op)
            run.append(dict(packet=packet,answer=m.truth(m.unpack(packet))))
        return run
    if not isinstance(request,dict) or 'left' not in request:
        raise ValueError('expected left, optional right and t')
    a=request['left']
    t=request.get('t',0)
    out=dict(t=t,closed=sorted(m.close(a,t)),active=m.truth(a),
             prices=[[k,v] for k,v in sorted(m.prices(a).items())])
    if 'right' in request:
        b=request['right']
        w=m.witness(a,b)
        out.update(same=m.close(a,t)==m.close(b,t),other=m.truth(b),witness=w)
        if out['same']!=(w is None or w['price']>t):
            raise ValueError('class and witness disagree')
    return out


def compare(known,target):
    """Can all future answers of target be deduced from the known menu?

    A support family is a monotone predicate. Evaluate additions from the
    same original state. Adding all addresses outside a minimal cut reveals
    exactly whether that cut is already hit. A union of visible cuts is
    therefore visible. If x is uncovered, U-H and U-H+x witness failure.
    """
    if not isinstance(known,list):
        raise ValueError('expected a list of support families')
    *src,dst=families([*known,target])
    atoms=frozenset().union(*dst,*(w for f in src for w in f))
    cuts=[(i,c) for i,f in enumerate(src) for c in delta.blocker(f,limit=50000)]
    recipe=[]
    for h in delta.blocker(dst,limit=50000):
        need=set(h)
        take=[]
        for i,c in cuts:
            if c<=h and need&c:
                take.append([i,sorted(c)])
                need-=c
        if need:
            x=min(need)
            a=atoms-h
            b=a|{x}
            return dict(recovers=False,cut=sorted(h),pivot=x,left=sorted(a),right=sorted(b))
        recipe.append([sorted(h),take])
    return dict(recovers=True,universe=sorted(atoms),unions=recipe)
