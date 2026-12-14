"""Compile many simultaneous questions onto the original bits.

An unfinished question licenses only probes essential to its residual function.
A finished one releases the caller. Menu sufficiency quantifies over *all* free
optima, including ties reached independently on the two possible replies.
"""
from functools import lru_cache
from itertools import chain

import pivotal
from inquire import members


class Jobs:
    def __init__(self,groups,extra=None,order=None):
        if not isinstance(groups,dict) or not groups or not all(type(k) is str for k in groups):
            raise ValueError('expected nonempty named raw questions')
        if extra is None:
            extra={}
        if not isinstance(extra,dict) or any(type(k) is not str or k in groups for k in extra):
            raise ValueError('fresh question names required')
        self.raw=sorted(groups)
        self.names=self.raw+sorted(extra)
        self.m=m=len(self.names)
        if m>8:
            raise ValueError('at most 8 questions in a joint menu')
        if order is None:
            order=self.raw
        if (not isinstance(order,list) or not all(type(x) is str and x in self.names for x in order)
                or len(set(order))!=len(order) or not set(self.raw)<=set(order)):
            raise ValueError('expected a priority list including every raw output')
        self.priority=[self.names.index(j) for j in order]
        paths=pivotal.families(groups[k] for k in self.raw)
        self.xs=sorted(frozenset().union(*chain.from_iterable(paths)))
        n=len(self.xs)
        if n>10:
            raise ValueError('use smaller factors or the X35 batch compiler for more than 10 atoms')
        self.mass=1<<n
        self.universe=all_rows=(1<<self.mass)-1
        vars_=[sum(1<<a for a in range(self.mass) if a>>i&1) for i in range(n)]
        def compose(g,lookup):
            out=0
            for p in g:
                prod=all_rows
                for k in p:
                    if k not in lookup:
                        raise ValueError('compound inputs must be names of raw questions')
                    prod&=lookup[k]
                out|=prod
            return out
        self.y=[compose(g,dict(zip(self.xs,vars_))) for g in paths]
        side=pivotal.families(extra[k] for k in sorted(extra))
        base=dict(zip(self.raw,self.y))
        self.y.extend(compose(g,base) for g in side)
        self.columns=vars_
        self.grad=[[(f^(f>>(1<<i)))&~yes for f in self.y] for i,yes in enumerate(vars_)]
        self.banks=(1<<(1<<m))-1
        self.includes=[sum(1<<k for k in range(1<<m) if k>>j&1) for j in range(m)]
        self.direct=(1<<len(self.raw))-1
        self.expanded=(1<<m)-1
        # Scope memo tables to a run. No retained reference from a module cache.
        self.info=lru_cache(None)(self._info)
        self.price=lru_cache(None)(self._price)
        self.accept=lru_cache(None)(self._accept)
        self.fixed=lru_cache(None)(self._fixed)

    def close(self):
        for f in (self.info,self.price,self.accept,self.fixed):
            f.cache_clear()

    def _info(self,s):
        live=sum(1<<j for j,p in enumerate(self.y) if 0<(s&p)<s)
        moves=[]
        if live:
            for i,v in enumerate(self.columns):
                if 0<(s&v)<s:
                    can=sum(1<<j for j,h in enumerate(self.grad[i]) if s&h)
                    if can:
                        moves.append((i,can,s&~v,s&v))
        return live,moves

    def _price(self,s):
        """Sum of reads over the full physical subcube and every optimal move."""
        live,moves=self.info(s)
        if not live:
            return 0,[]
        costs=[self.price(a)[0]+self.price(b)[0] for _,_,a,b in moves]
        v=min(costs)
        return s.bit_count()+v,[move for move,c in zip(moves,costs) if c==v]

    def _accept(self,s,left):
        """Bit K accepts exactly when that menu realizes the free optimum here."""
        live,_=self.info(s)
        if not live:
            return self.banks,[self.banks]*self.m
        ok=[0]*self.m
        for _,can,a,b in self.price(s)[1]:
            x=self.accept(a,left)[1]
            y=self.accept(b,left)[1]
            for j in members(can):
                ok[j]|=x[j]&y[j]&self.includes[j]
        start=0
        for v in ok:
            start|=v
        interrupt=self.accept(s,left-1)[0] if left else 0
        return start,[v|interrupt if live>>j&1 else start for j,v in enumerate(ok)]

    def _fixed(self,s,mode,held):
        """Global optimum inside a caller discipline. Trace ties in job, atom order."""
        live,moves=self.info(s)
        if not live:
            return 0,None
        if held>=0 and live>>held&1:
            jobs=[held]
        elif mode=='fixed':
            jobs=[next(j for j in self.priority if live>>j&1)]
        else:
            jobs=list(members(live&(self.direct if mode=='raw' else self.expanded)))
        v,j,i,a,b=min((self.fixed(a,mode,j)[0]+self.fixed(b,mode,j)[0],j,i,a,b)
                      for j in jobs for i,can,a,b in moves if can>>j&1)
        return s.bit_count()+v,(i,j,a,b)

    def minimal(self,mask):
        # Accepting menus are upward closed. Keep each one with no parent.
        return [[self.names[j] for j in members(k)] for k in members(mask)
                if not any(mask>>(k^(1<<j))&1 for j in members(k))]

    def solve(self,frontier=False):
        s=self.universe
        free=self.price(s)[0]
        loss=dict(free=free)
        for key in ('raw','expanded','fixed'):
            loss[key]=self.fixed(s,key,-1)[0]
        best={}
        front=[]
        for t in range(max(1,len(self.xs))):
            yes=self.accept(s,t)[0]
            front.append(self.minimal(yes))
            for name,k in [('raw',self.direct),('expanded',self.expanded)]:
                if yes>>k&1:
                    best.setdefault(name,t)
            if len(best)==2 and not frontier:
                break
            if t and yes==self.banks:
                break
        if len(best)!=2 or any((loss[k]==free)!=(t==0) for k,t in best.items()):
            raise ValueError('inconsistent interruption analysis')
        out=dict(mass=self.mass,loss=loss,interrupt=best,minimum=front[0],
                 outputs=self.names,atoms=self.xs,states=self.price.cache_info().currsize)
        if frontier:
            out['by_budget']=front
        return out

    def play(self,mode,read):
        if mode not in ('free','raw','expanded','fixed'):
            raise ValueError('unknown discipline')
        s,j=self.universe,-1
        trace=[]
        while self.info(s)[0]:
            if mode=='free':
                i,_,a,b=self.price(s)[1][0]
            else:
                i,j,a,b=self.fixed(s,mode,j)[1]
            value=read(self.xs[i])
            if type(value) is not bool:
                raise ValueError('expected one physical bit')
            s=b if value else a
            trace.append([None if j<0 else self.names[j],self.xs[i],int(value)])
        return dict(answers={k:bool(v&s) for k,v in zip(self.raw,self.y)},reads=trace)


def solve(groups,p=None):
    p={} if p is None else p
    if (not isinstance(p,dict) or set(p)-{'extra','order','at','frontier'}
            or type(p.get('frontier',False)) is not bool):
        raise ValueError('expected extra, order, at or frontier')
    model=Jobs(groups,p.get('extra'),p.get('order'))
    try:
        result=model.solve(p.get('frontier',False))
        if 'at' in p:
            state=pivotal.state(p['at'],set(model.xs))
            result['at']={mode:model.play(mode,state.__contains__) for mode in result['loss']}
        return result
    finally:
        model.close()


MODES=('free','raw','expanded','fixed','interrupt3','interrupt5')


def follow(policy,sites,mode,read):
    """Run one compact batch plan using a Boolean oracle on actual addresses."""
    if (mode not in MODES or len(sites)!=len(policy['counts'])
            or any(not isinstance(g,list) or len(g)!=n for g,n in zip(sites,policy['counts']))):
        raise ValueError('policy needs its original multiplicity profile and a valid mode')
    pool=[x for g in sites for x in g]
    if len(pool)!=len(set(pool)):
        raise ValueError('each address must occur exactly once')
    columns=[iter(g) for g in sites if g]
    k=policy['root'][MODES.index(mode)]
    used=[]
    while type(k) is int and k>=0:
        j,i,lo,hi=policy['nodes'][k]
        if (type(i) is not int or not 0<=i<len(columns) or j not in (0,1,2,3,5,6)
                or any(type(x) is not int or x>=k or x< -8 for x in (lo,hi))):
            raise ValueError('bad batch node')
        try:
            x=next(columns[i])
        except StopIteration as exc:
            raise ValueError('repeated physical probe') from exc
        v=read(x)
        if type(v) is not bool:
            raise ValueError('expected a physical bit')
        used.append([j,x,int(v)])
        k=hi if v else lo
    if type(k) is not int or not -8<=k<0:
        raise ValueError('bad leaf')
    return dict(answers=[(-1-k)>>j&1 for j in range(3)],reads=used)


def select(a,b,selectors):
    """Two incomparable payload assignments with bottom and top at the ends."""
    if (not isinstance(a,dict) or not isinstance(b,dict) or not a or set(a)!=set(b)
            or not all(isinstance(k,str) for k in a)):
        raise ValueError('the two questions need identical output names')
    if not isinstance(selectors,list) or len(selectors)!=2 or selectors[0]==selectors[1]:
        raise ValueError('two distinct fresh selectors required')
    keys=sorted(a)
    fs=pivotal.families([a[k] for k in keys]+[b[k] for k in keys]+[[selectors]])
    if set(selectors)&frozenset().union(*chain.from_iterable(fs[:-1])):
        raise ValueError('a selector occurs in the payload')
    new=[]
    for j in range(len(keys)):
        new.append([selectors]+[[selectors[t],*p] for t in (0,1) for p in fs[j+t*len(keys)]])
    return {k:[sorted(p) for p in g] for k,g in zip(keys,pivotal.families(new))}
