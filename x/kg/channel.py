"""Eliminate distinctions a receiver cannot act on. Charge messages and site reads separately."""
from functools import lru_cache
from heapq import heappop, heappush

import inquire

_popcount=getattr(int,'bit_count',lambda v:bin(v).count('1'))


def book(rows,weights):
    """One sender, every receiver column possible. Class IDs follow first occurrence.

    Equal-mass nodes in the prefix tree use the least original row number.
    The returned code and representative let the receiver recover *its* answer.
    """
    if (not rows or len(rows)>8192 or len(rows)!=len(weights)
            or not all(inquire.positive(w) for w in weights)):
        raise ValueError('expected 1..8192 rows with positive integer weights')
    names={}
    rep=[]
    masses=[]
    ids=[]
    for i,(row,w) in enumerate(zip(rows,weights)):
        key=inquire.key(row)
        k=names.setdefault(key,len(names))
        if k==len(rep):
            rep.append(i)
            masses.append(0)
        ids.append(k)
        masses[k]+=w
    queue=[]
    codes=['']*len(rep)
    for k,w in enumerate(masses):
        heappush(queue,(w,rep[k],[k]))
    while len(queue)>1:
        w,i,x=heappop(queue)
        v,j,y=heappop(queue)
        for bit,klass in [('0',x),('1',y)]:
            for k in klass:
                codes[k]=bit+codes[k]
        heappush(queue,(w+v,min(i,j),x+y))
    return dict(classes=ids,representatives=rep,codes=codes,masses=masses,
                fixed=(len(rep)-1).bit_length(),loss=sum(w*len(c) for w,c in zip(masses,codes)))


def partition(data):
    rows=data['rows']
    if (not isinstance(rows,list) or not rows or not isinstance(rows[0],list)
            or not rows[0] or any(not isinstance(r,list) or len(r)!=len(rows[0]) for r in rows)):
        raise ValueError('expected a nonempty rectangular action table')
    return book(rows,data.get('weights',[1]*len(rows)))


def validate(g):
    if not isinstance(g,(tuple,list)) or not 1<=len(g)<=64:
        raise ValueError('expected 1..64 sites')
    if any(type(r) is not int or not 0<=r<1<<len(g) or (r>>j)&1 for j,r in enumerate(g)):
        raise ValueError('invalid neighbor bitmask')
    if any(not g[j]>>i&1 for i,row in enumerate(g) for j in inquire.members(row)):
        raise ValueError('asymmetric pair')


def live(g,s,marked):
    """Possible success iff an edge contains the ones and avoids all known zeroes."""
    if not marked:
        return any(g[i]&s for i in inquire.members(s))
    if len(marked)==1:
        return bool(g[marked[0]]&s)
    return len(marked)==2 and bool(g[marked[0]]>>marked[1]&1)


def inspect(g,read,order=None,adapt=False,probability=(1,2)):
    """The read callback is the sole source of unknown bits. Returns the pair or empty.

    'order' governs the zero prefix. After one mark, adapt=True uses the
    optimal two-block order under iid Bernoulli probability (numerator,denominator).
    """
    n=len(g)
    if order is None:
        order=list(range(n))
    if sorted(order)!=list(range(n)):
        raise ValueError('invalid order')
    p,d=probability
    if not (type(p) is int and type(d) is int and 0<p<d):
        raise ValueError('invalid probability')
    trace=[]
    s=(1<<n)-1
    marked=[]
    while s and live(g,s,marked):
        if adapt and len(marked)==1:
            friends=s&g[marked[0]]
            a=_popcount(friends)
            first=friends if 2*(d-p)**a>d**a else s^friends
            order=list(inquire.members(first))+list(inquire.members(s^first))
            adapt=False
        i=order[0]
        order=order[1:]
        value=read(i)
        if value not in (0,1):
            raise ValueError('expected bit')
        trace.append([i,value])
        if value:
            marked.append(i)
        s^=1<<i
    return (sorted(marked) if not s and live(g,s,marked) else []),trace


def after_one(n,a):
    """Fair cost of n unread sites, a potential partners, scaled by 2**n."""
    return (1<<(n+1))+(1<<(a+1))-4-2*a if a else 0


def optimize(g):
    """Fair, unrestricted order. Store only the path before finding the first one."""
    validate(g)
    if len(g)>17:
        raise ValueError('use experiments/X34/order.cpp for 18..23 sites')
    @lru_cache(None)
    def dp(s):
        if not live(g,s,[]):
            return 0,None
        n=_popcount(s)
        cost,i=min((dp(s^(1<<i))[0]+after_one(n-1,_popcount(g[i]&s)),i)
                   for i in inquire.members(s))
        return (1<<n)+cost,i
    s=(1<<len(g))-1
    try:
        cost=dp(s)[0]
        order=[]
        while dp(s)[1] is not None:
            i=dp(s)[1]
            order.append(i)
            s^=1<<i
        return dict(loss=cost,mass=1<<len(g),order=order+list(inquire.members(s)))
    finally:
        dp.cache_clear()


def policy(data):
    g=data['edges']
    model=optimize(g)
    if 'bits' in data:
        values=data['bits']
        if len(values)!=len(g) or any(v not in (0,1) for v in values):
            raise ValueError('expected one bit per site')
        model['pair'],model['trace']=inspect(g,values.__getitem__,model['order'],True)
    return model
