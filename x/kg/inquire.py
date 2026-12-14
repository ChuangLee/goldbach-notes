"""Compile an exact experiment from a finite set of competing worlds.

A column is any finite observation with an integer query price. A world is
a row of readings, an action label, and a nonnegative integer frequency.
Zero frequency declares an impossible world. A collision of distinct active
actions is reported with its witnesses instead of being resolved by frequency.
"""
from functools import lru_cache
from itertools import combinations
import json


def key(v):
    return json.dumps(v,sort_keys=True,ensure_ascii=False,separators=(',',':'),allow_nan=False)


def positive(v):
    return type(v) is int and v>0


def members(m):
    while m:
        b=m&-m
        yield b.bit_length()-1
        m-=b


class Questions:
    """Cache observation partitions, independently of actions and weights."""
    def __init__(self,rows,prices=None):
        if not rows or not rows[0] or len(rows)>512 or len(rows[0])>128:
            raise ValueError('expected 1..512 worlds and 1..128 readings')
        n,self.k=len(rows),len(rows[0])
        if any(len(r)!=self.k for r in rows):
            raise ValueError('unequal reading widths')
        self.prices=[1]*self.k if prices is None else prices
        if len(self.prices)!=self.k or not all(positive(c) for c in self.prices):
            raise ValueError('positive integer prices only')
        self.n=n
        self.rows=rows
        self.columns=[]
        self.cache={}
        for j in range(self.k):
            groups={}
            for i,r in enumerate(rows):
                a=key(r[j])
                groups[a]=groups.get(a,0)|(1<<i)
            self.columns.append(tuple(groups.items()))

    def cuts(self,s):
        if s not in self.cache:
            if len(self.cache)>50000:
                raise ValueError('too many distinct experiments')
            split={}
            for j,col in enumerate(self.columns):
                parts=tuple((a,s&m) for a,m in col if s&m)
                # Questions inducing the same partition differ only in cost and ID.
                if len(parts)>1:
                    part=tuple(sorted(x for a,x in parts))
                    rank=self.prices[j],j
                    if part not in split or rank<split[part][0]:
                        split[part]=(rank,parts)
            self.cache[s]=tuple((c,j,p) for (c,j),p in split.values())
        return self.cache[s]

    def compile(self,labels,weights=None):
        weights=[1]*self.n if weights is None else weights
        if (len(labels)!=self.n or len(weights)!=self.n or not any(weights)
                or any(type(x) is not int or x<0 for x in weights)):
            raise ValueError('expected one label and nonnegative weight per world')
        classes={}
        seen={}
        root=0
        for i,(x,y,w) in enumerate(zip(self.rows,labels,weights)):
            if not w:
                continue
            code=key(x)
            if code in seen and key(labels[seen[code]])!=key(y):
                return dict(collision=[seen[code],i])
            seen[code]=i
            b=1<<i
            classes[key(y)]=classes.get(key(y),0)|b
            root|=b
        group=[classes.get(key(y),0) for y in labels]
        @lru_cache(None)
        def mass(s):
            if not s:
                return 0
            bit=s&-s
            return weights[bit.bit_length()-1]+mass(s-bit)
        @lru_cache(None)
        def solve(s):
            a=(s&-s).bit_length()-1
            if s&~group[a]==0:
                return 0,0,-1,()
            win=None
            total=mass(s)
            for price,j,parts in self.cuts(s):
                cost=total*price
                worst=price
                for v,m in parts:
                    vcost,limit,_,_=solve(m)
                    cost+=vcost
                    worst=max(worst,price+limit)
                value=cost,worst,j,parts
                if win is None or value<win:
                    win=value
            if win is None:
                raise ValueError('unseparated worlds')
            return win
        def render(s):
            _,_,j,p=solve(s)
            if j<0:
                return dict(out=labels[(s&-s).bit_length()-1])
            return dict(ask=j,cost=self.prices[j],arms=[[json.loads(v),render(m)] for v,m in sorted(p)])
        try:
            loss,worst,_,_=solve(root)
            tree=render(root)
            return dict(collision=None,tree=tree,mass=mass(root),loss=loss,worst=worst,
                        subproblems=solve.cache_info().currsize)
        finally:
            solve.cache_clear()
            mass.cache_clear()


def run(tree,read):
    """The only interaction with the unknown row is through read(column)."""
    trace=[]
    while 'ask' in tree:
        j=tree['ask']
        v=read(j)
        trace.append([j,v,tree['cost']])
        tree=next((p for u,p in tree['arms'] if key(u)==key(v)),None)
        if tree is None:
            raise ValueError('observation outside the declared world set')
    return [tree['out'],trace]


def solve(data):
    return Questions(data['rows'],data.get('prices')).compile(data['labels'],data.get('weights'))


def parity(v):
    return bin(v).count('1')%2


def binary(d):
    if type(d) is not int or not 1<=d<=6:
        raise ValueError('expected 1..6 bits')
    return [[parity(u&v) for u in range(1,1<<d)] for v in range(1<<d)]


@lru_cache(None)
def kernels(d):
    """All subspaces of F2^d once, with a cheapest fixed parity basis for each kernel."""
    if type(d) is not int or not 1<=d<=6:
        raise ValueError('expected 1..6 bits')
    layers=[{1:()}]
    for codim in range(1,d+1):
        used={}
        for previous in layers[-1]:
            for a in range(1,1<<d):
                if previous>>a&1:
                    continue
                new=previous|sum(1<<(x^a) for x in members(previous))
                if new in used:
                    continue
                # Construct a basis for the orthogonal complement in lexicographic order.
                axes=[]
                span={0}
                for u in range(1,1<<d):
                    if u not in span and not any(parity(u&x) for x in members(new)):
                        axes.append(u)
                        span.update([v^u for v in span])
                used[new]=tuple(axes)
        layers.append(used)
    return sorted([(0,tuple(1<<j for j in range(d)))]+
                  [(m-1,b) for layer in layers[1:] for m,b in layer.items()],
                  key=lambda t:(len(t[1]),t[1]))


def fixed_parity(d,labels,weights):
    """A fixed report suffices iff its kernel avoids each cross-label difference."""
    if len(labels)!=1<<d or len(weights)!=len(labels) or not any(weights):
        raise ValueError('expected a full cube')
    bad=0
    for i,j in combinations([i for i,w in enumerate(weights) if w],2):
        if labels[i]!=labels[j]:
            bad|=1<<(i^j)
    return list(next(b for m,b in kernels(d) if not m&bad))
