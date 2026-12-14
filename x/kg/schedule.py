"""Compile many simultaneous questions onto the original bits.

An unfinished question licenses only probes essential to its residual function.
A finished one releases the caller. Menu sufficiency quantifies over *all* free
optima, including ties reached independently on the two possible replies.
"""
from functools import lru_cache
from fractions import Fraction
from itertools import chain
from math import prod

import pivotal
from inquire import members


def rate(r):
    if (not isinstance(r,list) or len(r)!=3 or any(type(x) is not int for x in r)
            or not 0<r[0]<r[1] or r[2]<1):
        raise ValueError('expected [positive numerator, larger denominator, positive price]')
    p=Fraction(*r[:2])
    return [p.numerator,p.denominator,r[2]]


def rate_map(rows):
    if (not isinstance(rows,list) or any(not isinstance(r,list) or len(r)!=4
            or type(r[0]) not in (str,int) or r[0]=='' for r in rows)
            or len({r[0] for r in rows})!=len(rows) or len({type(r[0]) for r in rows})>1):
        raise ValueError('expected one named rate per address')
    return {r[0]:rate(r[1:]) for r in rows}


def ratios(r):
    u,d,c=r
    return Fraction(c*d,d-u),Fraction(c*d,u)


def floor_of(rates):
    return [min(v) for v in zip(*(ratios(r) for r in rates))]


class Jobs:
    def __init__(self,groups,extra=None,order=None,rates=None):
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
        if rates is None:
            rates=[1,2,1]
        if isinstance(rates,list) and rates and type(rates[0]) is int:
            self.rates=[rate(rates)]*n
        else:
            values=rate_map(rates)
            if values.keys()!=set(self.xs):
                raise ValueError('provide exactly the active addresses')
            self.rates=[values[k] for k in self.xs]
        self.mass=prod(d for u,d,c in self.rates)
        self.fair=all(d==2 for u,d,c in self.rates)
        self.universe=all_rows=(1<<(1<<n))-1
        vars_=[sum(1<<a for a in range(1<<n) if a>>i&1) for i in range(n)]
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
        self.weight=int.bit_count if self.fair else lru_cache(None)(self._weight)

    def _weight(self,s):
        # The least and greatest assignments are the corners of the
        # remaining cube. Fixed bits contribute one numerator, free bits d.
        lo,hi=(s&-s).bit_length()-1,s.bit_length()-1
        return prod(u if lo>>i&1 else d if hi>>i&1 else d-u
                    for i,(u,d,c) in enumerate(self.rates))

    def close(self):
        for f in (self.info,self.price,self.accept,self.fixed):
            f.cache_clear()
        if not self.fair:
            self.weight.cache_clear()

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
        weight=self.weight(s)
        costs=[weight*self.rates[i][2]+self.price(a)[0]+self.price(b)[0] for i,_,a,b in moves]
        v=min(costs)
        return v,[move for move,c in zip(moves,costs) if c==v]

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
        weight=self.weight(s)
        v,j,i,a,b=min((weight*self.rates[i][2]+self.fixed(a,mode,j)[0]+self.fixed(b,mode,j)[0],j,i,a,b)
                      for j in jobs for i,can,a,b in moves if can>>j&1)
        return v,(i,j,a,b)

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
    if (not isinstance(p,dict) or set(p)-{'extra','order','at','frontier','rates'}
            or type(p.get('frontier',False)) is not bool):
        raise ValueError('expected extra, order, at, rates or frontier')
    model=Jobs(groups,p.get('extra'),p.get('order'),p.get('rates'))
    try:
        result=model.solve(p.get('frontier',False))
        if 'rates' in p:
            result['rates']=[[x,*r] for x,r in zip(model.xs,model.rates)]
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
        if k>=len(policy['nodes']) or not isinstance(policy['nodes'][k],list) or len(policy['nodes'][k])!=4:
            raise ValueError('invalid batch plan node')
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


# The sufficient statistic for arbitrary depth. See experiments/X35/RESULTS.md.
# An inherited job may be abandoned before the first actual read, for one stop.
def _held(model,s,bank):
    jobs=list(members(bank))
    found={}
    for left in range(len(model.xs)+2):
        ok=model.accept(s,left)[1]
        for j in jobs:
            if ok[j]>>bank&1:
                found.setdefault(model.names[j],left)
        if len(found)==len(jobs):
            return found
    raise ValueError('menu cannot follow a free tree')


def _fraction(x):
    return [x.numerator,x.denominator]


def profile(groups,p=None):
    """Minimal worst interruptions for every inherited job at free mean price.

    Keep only strict improvements obtained if a specific optimal first bit
    could be used even by a job that cannot normally probe it. Such offers
    matter only next to a leaf whose every raw output copies that same bit.
    """
    p={} if p is None else p
    if not isinstance(p,dict) or set(p)-{'extra','rates'} or not isinstance(p.get('extra',{}),dict):
        raise ValueError('expected optional extra jobs and rates')
    extra=p.get('extra',{})
    a=Jobs(groups,extra,rates=p.get('rates'))
    try:
        s=a.universe
        if a.info(s)[0]!=a.expanded:
            raise ValueError('every job in a selector branch must be nonconstant')
        price,options=a.price(s)
        mean=Fraction(price,a.mass)
        shape={k:sorted(sorted(v) for v in g) for k,g in zip(sorted(extra),
               pivotal.families(extra[j] for j in sorted(extra)))}
        out=dict(jobs=a.raw,extra=shape,mean=_fraction(mean))
        if 'rates' in p:
            out['rates']=[[x,*r] for x,r in zip(a.xs,a.rates)]
            out['floor']=list(map(_fraction,floor_of(a.rates)))
        if len(a.xs)==1:
            out['literal']=a.xs[0]
        for key,bank in (('raw',a.direct),('expanded',a.expanded)):
            held=_held(a,s,bank)
            relief=[]
            for i,can,lo,hi in options:
                if can&bank==bank:
                    continue
                x,y=_held(a,lo,bank),_held(a,hi,bank)
                changed={k:max(x[k],y[k]) for k,v in held.items() if max(x[k],y[k])<v}
                if changed:
                    relief.append([a.xs[i],changed])
            out[key]=held
            if relief:
                out[key+'_relief']=relief
        return out
    finally:
        a.close()


def _validate_profile(x):
    if not isinstance(x,dict) or set(x)-{
            'jobs','extra','mean','literal','raw','expanded','raw_relief','expanded_relief','rates','floor'}:
        raise ValueError('unexpected selector profile')
    jobs=x.get('jobs')
    extra=x.get('extra')
    mean=x.get('mean')
    if (not isinstance(jobs,list) or not jobs or not all(type(k) is str for k in jobs)
            or sorted(set(jobs))!=jobs or not isinstance(extra,dict) or set(jobs)&set(extra)
            or not all(type(k) is str for k in extra) or len(jobs)+len(extra)>8
            or not isinstance(mean,list) or len(mean)!=2
            or not all(type(n) is int and n>0 for n in mean)):
        raise ValueError('invalid job bank or expected price')
    for g in pivotal.families(extra.values()):
        if not g or any(not w or not w<=set(jobs) for w in g):
            raise ValueError('invalid extra question')
    q=Fraction(*mean)
    def address(v):
        return type(v) in (int,str) and v!=''
    weighted='rates' in x
    if (q<1 or (not weighted and (q==1)!=('literal' in x))
            or weighted!=('floor' in x)
            or 'literal' in x and not address(x['literal'])):
        raise ValueError('invalid literal price')
    if weighted:
        rates=rate_map(x['rates'])
        f=x['floor']
        if (not rates or not isinstance(f,list) or len(f)!=2 or
                any(not isinstance(t,list) or len(t)!=2 or any(type(v) is not int or v<1 for v in t) for t in f)
                or any(Fraction(*t)>m or Fraction(*t)<=1 for t,m in zip(f,floor_of(rates.values())))):
            raise ValueError('invalid price bounds')
        if 'literal' in x and (set(rates)!={x['literal']} or q!=rates[x['literal']][2]
                 or f!=list(map(_fraction,floor_of(rates.values())))):
            raise ValueError('inconsistent literal')
    for key in ('raw','expanded'):
        vals=x.get(key)
        names=set(jobs) if key=='raw' else set(jobs)|set(extra)
        if (not isinstance(vals,dict) or set(vals)!=names or
                any(type(v) is not int or v<0 or ('literal' in x and v) for v in vals.values())
                or max(vals.values())>min(vals.values())+1):
            raise ValueError('invalid interruption costs')
        edits=x.get(key+'_relief',[])
        if not isinstance(edits,list):
            raise ValueError('expected a list of first-probe improvements')
        seen=set()
        for row in edits:
            if (not isinstance(row,list) or len(row)!=2 or not address(row[0]) or row[0] in seen
                    or (weighted and row[0] not in rates)
                    or not isinstance(row[1],dict) or not row[1]
                    or any(k not in vals or type(v) is not int or not 0<=v<vals[k]
                           for k,v in row[1].items())):
                raise ValueError('invalid exceptional first probe')
            seen.add(row[0])
    return q


def combine(a,b,p=None):
    """Compose summaries without expanding truth tables or assuming disjoint payloads.

    Selectors are fresh independent addresses. A double denotes selecting
    between two copies of the same summary with a fresh pair of selectors.
    """
    p={} if p is None else p
    if (not isinstance(p,dict) or set(p)-{'double','selectors'} or type(p.get('double',0)) is not int
            or not 0<=p.get('double',0)<=1024):
        raise ValueError('expected selectors or 0..1024 fair self-compositions')
    x,y=_validate_profile(a),_validate_profile(b)
    if a['jobs']!=b['jobs'] or a['extra']!=b['extra']:
        raise ValueError('incompatible job definitions')
    out=dict(jobs=a['jobs'],extra=a['extra'])
    weighted='selectors' in p
    if weighted!=('rates' in a) or weighted!=('rates' in b):
        raise ValueError('use explicit selectors with two priced profiles')
    if weighted:
        selectors=p['selectors']
        if not isinstance(selectors,list) or len(selectors)!=2 or 'double' in p:
            raise ValueError('expected two fresh selector rates')
        left,right=rate_map(a['rates']),rate_map(b['rates'])
        rates={**left,**right}
        if len({type(k) for k in rates})!=1 or any(left[k]!=right[k] for k in left.keys()&right.keys()):
            raise ValueError('inconsistent shared address')
        s,t=map(rate,selectors)
        rs,rt=ratios(s),ratios(t)
        for obj in (a,b):
            for coord,f in enumerate(obj['floor']):
                if Fraction(*f)<max(rs[coord],rt[coord]):
                    raise ValueError('selector exceeds the zero or one price bound')
        ps,pt=Fraction(*s[:2]),Fraction(*t[:2])
        q=s[2]+t[2]+ps*(1-pt)*x+(1-ps)*pt*y
        # New anonymous selectors never alias original payload sites.
        out['rates']=[[k,*r] for k,r in sorted(rates.items())]
        out['floor']=list(map(_fraction,floor_of([s,t])))
    else:
        q=2+(x+y)/4
        q=4+(q-4)/(1<<p.get('double',0))
    out['mean']=_fraction(q)
    for key in ('raw','expanded'):
        costs={k:max(a[key][k],b[key][k]) for k in a[key]}
        for j,(side,other) in enumerate(((a,b),(b,a))):
            if 'literal' in side:
                if weighted:
                    z,o=(rs[0],rt[1]) if j==0 else (rt[0],rs[1])
                    if ratios(rates[side['literal']])!=(z,o):
                        continue
                for atom,better in other.get(key+'_relief',[]):
                    if atom==side['literal']:
                        costs.update(better)
        ceiling=1+min(costs.values())
        out[key]={k:min(v,ceiling) for k,v in costs.items()}
    return out



def advance(request,p=None):
    """Continue a batch program from an ordered transcript of paid bits."""
    p={} if p is None else p
    if (not isinstance(request,dict) or not isinstance(request.get('policy'),dict)
            or not isinstance(request.get('sites'),list) or not isinstance(p,dict)
            or set(p)-{'mode','seen'} or not isinstance(p.get('seen',[]),list)):
        raise ValueError('expected a batch policy, sites, mode and paid observations')
    policy,sites=request['policy'],request['sites']
    mode,seen=p.get('mode','free'),p.get('seen',[])
    if (not all(isinstance(policy.get(k),list) for k in ('counts','root','nodes'))
            or len(policy['root'])!=len(MODES)
            or not all(isinstance(g,list) and all(type(x) is int for x in g) for g in sites)):
        raise ValueError('invalid batch plan')
    pos=0

    class Next(Exception):
        pass

    def read(x):
        nonlocal pos
        if pos==len(seen):
            raise Next(x)
        row=seen[pos]
        pos+=1
        if (not isinstance(row,list) or len(row)!=2 or type(row[0]) is not int or x!=row[0]
                or type(row[1]) is not int or row[1] not in (0,1)):
            raise ValueError('expected paid site '+str(x)+' and a bit')
        return bool(row[1])
    try:
        out=follow(policy,sites,mode,read)
    except Next as exc:
        return dict(ask=exc.args[0],paid=pos)
    if pos<len(seen):
        raise ValueError('unused observations after the answer')
    return dict(answers=out['answers'],paid=pos)
