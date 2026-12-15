"""Synthesize a right inverse on a box of observations.

An input is a vector of nonnegative quadratic polynomials on Boolean sites.
An address may denote several indistinguishable sites only in the linear part.
The fixed observations are class totals. Each generated word consists of
disjoint, ordered intervals of swaps. A word can be used at any prefix length.

The value of a missing coordinate is its fixed floor. Exact certificates are
checked separately from the heuristic choice of a linear subset.
"""
from collections import Counter,defaultdict
from hashlib import sha256
import json
from layers import maxflow


def digest(obj):
    return sha256(json.dumps(obj,separators=(',',':'),ensure_ascii=False,sort_keys=True).encode()).hexdigest()


def name(x):
    return isinstance(x,str) and bool(x)


def amounts(v):
    return isinstance(v,dict) and all(name(j) and type(w) is int and w>=0 for j,w in v.items())


class Space:
    def __init__(self,doc):
        if (not isinstance(doc,dict) or set(doc)!={'cells','fixed','cross'} or not amounts(doc['fixed'])
                or not isinstance(doc['cells'],list) or not isinstance(doc['cross'],list)):
            raise ValueError('expected cells, fixed, cross')
        self.fixed=doc['fixed']
        self.ref=digest(doc)
        self.sites={}
        self.counts={}
        self.classes=Counter()
        self.cross=[]
        for r in doc['cells']:
            if not isinstance(r,list) or len(r)!=5:
                raise ValueError('expected [id,class,linear,capacity,selected]')
            k,a,links,n,p=r
            if (not name(k) or k in self.sites or not name(a) or not isinstance(links,list)
                    or not all(name(t) and t in self.fixed for t in links)
                    or type(n) is not int or type(p) is not int or not 0<=p<=n):
                raise ValueError('bad cell '+str(k))
            self.sites[k]=(a,links.copy(),n)
            self.counts[k]=p
            self.classes[a]+=p
        for edge in doc['cross']:
            if not isinstance(edge,list) or len(edge)!=3 or not all(map(name,edge)):
                raise ValueError('expected [left,right,output]')
            u,v,j=edge
            if (j not in self.fixed or any(k not in self.sites or self.sites[k][2]!=1 for k in [u,v])):
                raise ValueError('quadratic address must be a singleton')
            if u==v:
                self.sites[u][1].append(j)
            else:
                self.cross.append((u,v,j))

    def evaluate(self,selected):
        out=self.fixed.copy()
        if not amounts(selected) or selected.keys()-self.sites.keys():
            raise ValueError('unknown or invalid selected cell')
        totals=dict.fromkeys(self.classes,0)
        for k,p in selected.items():
            a,links,n=self.sites[k]
            if p>n:
                raise ValueError('exhausted cell')
            totals[a]+=p
            for j in links:
                out[j]+=p
        if totals!=self.classes:
            raise ValueError('class totals changed')
        for u,v,j in self.cross:
            out[j]+=selected.get(u,0)*selected.get(v,0)
        return out

    def lower(self):
        # Ignore cross effects except singletons. When capacity already
        # forces presence, any remaining nonnegative effects can only help.
        n=self.classes.copy()
        for a,links,size in self.sites.values():
            if not links:
                n[a]-=size
        return {a:b for a,b in n.items() if b>0}


def network(supply,capacity,want):
    # One neutral label per control in that primary class. Each available
    # destination contributes exactly one to exactly one coordinate.
    rows={j:i+2 for i,j in enumerate(sorted(want))}
    cols={a:i+2+len(rows) for i,a in enumerate(sorted(capacity))}
    edges=[(0,x,want[j]) for j,x in rows.items()]
    ids={}
    for j,a in sorted(supply):
        ids[j,a]=len(edges)
        edges.append((rows[j],cols[a],supply[j,a]))
    edges.extend((x,1,capacity[a]) for a,x in cols.items())
    cut,flow=maxflow(len(rows)+len(cols)+2,edges)
    chosen={k:flow[i] for k,i in ids.items() if flow[i]}
    paid=sum(n for x,y,n in edges if x in cut and y not in cut)
    assert paid==sum(chosen.values())
    return chosen,dict(value=paid,outputs=[j for j,x in rows.items() if x in cut],
                       classes=[a for a,x in cols.items() if x in cut])


def linear(space,want,blocked):
    """A cut here limits only this particular family of controls."""
    need=space.classes.copy()
    base={}
    neutral=defaultdict(list)
    target=defaultdict(list)
    supply=Counter()
    for k,(a,links,n) in space.sites.items():
        if k in blocked or not n:
            continue
        if not links and need[a]:
            m=min(n,need[a])
            base[k]=m
            need[a]-=m
            neutral[a].append([k,m,0])
        if len(links)==1:
            key=links[0],a
            target[key].append([k,n,0])
            supply[key]+=n
    short={a:b for a,b in need.items() if b}
    if short:
        return dict(status='unresolved',neutral_short=short)
    flow,cut=network(supply,space.classes,want)
    high=space.fixed.copy()
    words=defaultdict(list)
    for (j,a),budget in flow.items():
        while budget:
            left=neutral[a]
            right=target[j,a]
            u,b,i=left[-1]
            v,d,h=right[-1]
            t=min(b-i,d-h,budget)
            words[j].append([u,i,v,h,t])
            high[j]+=t
            left[-1][2]+=t
            right[-1][2]+=t
            budget-=t
            if b==i+t:
                left.pop()
            if d==h+t:
                right.pop()
    return dict(status='box' if sum(want.values())==cut['value'] else 'partial',
                base=base,words=dict(words),high=high,linear_cut=cut)


def solve(doc,p=None):
    space=Space(doc)
    actual=space.evaluate(space.counts)
    if p is None:
        p={}
    if not isinstance(p,dict) or set(p)-{'to'}:
        raise ValueError('expected optional to: output ceilings above fixed floor')
    to=p.get('to',actual)
    if (not amounts(to) or to.keys()!=actual.keys() or
            any(to[k]<v for k,v in space.fixed.items())):
        raise ValueError('expected all output ceilings at or above fixed floor')
    header=dict(input=space.ref,actual=actual,low=space.fixed,to=to)
    lower=space.lower()
    if lower:
        return dict(header,status='forced',excess=lower)
    want={k:v-space.fixed[k] for k,v in to.items()}
    # Try a small set of vertex covers. A failed cover never refutes a box.
    edges=[(u,v) for u,v,j in space.cross]
    covers=[set(t for e in edges for t in e)]
    if edges:
        for order in (0,1):
            block=set()
            for e in sorted(edges):
                if not block.intersection(e):
                    block.add(e[order])
            covers.append(block)
    result=None
    for b in covers:
        test=linear(space,want,b)
        if result is None or (test['status']!='unresolved' and (
                result['status']=='unresolved' or sum(test['high'].values())>sum(result['high'].values()))):
            result=test
        if test['status']=='box':
            break
    result=dict(header,**result)
    if result['status'] in ('box','partial'):
        verify(doc,result)
    return result


def verify(doc,program):
    """Check all integer prefixes by disjointness and a polynomial identity."""
    s=Space(doc)
    if program['input']!=s.ref or program['low']!=s.fixed or program['actual']!=s.evaluate(s.counts):
        raise ValueError('input, observations or fixed terms disagree')
    if program['status']=='forced':
        if not s.lower() or program['excess']!=s.lower():
            raise ValueError('no capacity deficit')
        return True
    if program['status'] not in ('box','partial'):
        raise ValueError('no certificate')
    base=program['base']
    if s.evaluate(base)!=s.fixed:
        raise ValueError('incorrect lower corner')
    targets=set(k for k,v in base.items() if v)
    intervals=defaultdict(list)
    high=s.fixed.copy()
    for j,words in program['words'].items():
        if j not in s.fixed:
            raise ValueError('unknown output')
        for u,i,v,h,t in words:
            if (any(type(z) is not int or z<0 for z in [i,h,t]) or not t
                    or u not in s.sites or v not in s.sites):
                raise ValueError('invalid address')
            if (s.sites[u][0]!=s.sites[v][0] or s.sites[u][1] or s.sites[v][1]!=[j]
                    or i+t>base.get(u,0) or base.get(v,0)>h or h+t>s.sites[v][2]):
                raise ValueError('not a unit switch')
            targets.add(v)
            intervals[u].append((i,i+t))
            intervals[v].append((h,h+t))
            high[j]+=t
    for group in intervals.values():
        active=sorted(group)
        if any(u[1]>v[0] for u,v in zip(active,active[1:])):
            raise ValueError('overlapping controls')
    if any(u in targets and v in targets for u,v,_ in s.cross):
        raise ValueError('unpaid cross term')
    to=program['to']
    if (not amounts(to) or to.keys()!=high.keys() or high!=program['high']
            or any(high[k]>to[k] for k in high) or (to==high)!=(program['status']=='box')):
        raise ValueError('wrong output range')
    return True


def replay(doc,program,at):
    verify(doc,program)
    if (program['status'] not in ('box','partial') or not amounts(at)
            or at.keys()-program['low'].keys()):
        raise ValueError('expected absolute coordinates within the recorded box')
    dest=dict(program['low'],**at)
    chosen=Counter(program['base'])
    moves=[]
    for j,x in dest.items():
        if not program['low'][j]<=x<=program['high'][j]:
            raise ValueError('outside box '+j)
        n=x-program['low'][j]
        for u,i,v,h,t in program['words'].get(j,()):
            paid=min(t,n)
            chosen[u]-=paid
            chosen[v]+=paid
            n-=paid
            if paid:
                moves.append([u,i,v,h,paid])
    assert Space(doc).evaluate(chosen)==dest
    return dict(at=dest,selected={k:v for k,v in chosen.items() if v},moves=moves)
