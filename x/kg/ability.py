"""Finite experiments with memory and irreversible actions.

An unknown world is fixed.  A mode is implementation state, not public
information.  The experimenter sees replies only.  A strategy can stop at
any time.  Actions need not leave the original specimen available.
"""
from collections import defaultdict
from functools import lru_cache
from itertools import combinations, product
import json


def token(v):
    return json.dumps(v, ensure_ascii=False, sort_keys=True, separators=(',', ':'), allow_nan=False)


def labels(values):
    ids = {}
    return tuple(ids.setdefault(value, len(ids)) for value in values)


def partition(read):
    return labels(map(token, read))


def refines(p, q):
    """Everything decidable from q is decidable from p, on the same domain."""
    seen = {}
    return all(seen.setdefault(i, j) == j for i, j in zip(p, q, strict=True))


def join(p, q):
    """The finest partition coarser than both. This loses information."""
    parent = list(range(len(p)))

    def root(i):
        while parent[i] != i:
            parent[i] = parent[parent[i]]
            i = parent[i]
        return i

    for row in (p, q):
        first = {}
        for i, v in enumerate(row):
            parent[root(i)] = root(first.setdefault(v, i))
    return labels(root(i) for i in range(len(p)))


def pareto(pool):
    """Keep the cheapest plan per partition, then remove dominated plans."""
    keep = {}
    size = {}
    for p in sorted(pool, key=lambda p: (pool[p][0], -len(set(p)), p)):
        cost = pool[p][0]
        degree = len(set(p))
        if any(size[q] > degree and refines(q,p) for q in keep):
            continue
        size[p] = degree
        keep[p] = pool[p]
    return keep


def names(xs):
    if (not isinstance(xs,list) or not xs or
            not all(isinstance(t,str) and t for t in xs) or len(set(xs))!=len(xs)):
        raise ValueError("expected distinct world names")
    return xs


def natural(v):
    if type(v) != int or v < 0:
        raise ValueError("expected nonnegative integer")
    return v


def vector(x,n):
    if not isinstance(x,list) or len(x)!=n:
        raise ValueError("one entry per world required")
    for v in x:
        token(v)
    return x


class Experiment:
    """Rows [mode, name, price, replies by world, next mode(s)].

    Null is absorbing. Mode names and action availability do not carry a
    free observation. A given action name always has the same known price.
    """
    def __init__(self,spec):
        if (not isinstance(spec,dict) or not {'worlds','actions','budget'} <= spec.keys()
                or set(spec)-{'worlds','budget','actions','given','start'}):
            raise ValueError("expected worlds, budget, actions and optional given, start")
        self.worlds=names(spec['worlds'])
        n=len(self.worlds)
        self.budget=natural(spec['budget'])
        self.given=vector(spec.get('given',[None]*n),n)
        self.moves={None:{}}
        self.price={}
        def successors(mode):
            dest = vector(mode if isinstance(mode,list) else [mode]*n,n)
            if any(k is not None and (not isinstance(k,str) or not k) for k in dest):
                raise ValueError("mode must be a name or null")
            return dest
        self.start=successors(spec.get('start','@'))
        if not isinstance(spec['actions'],list):
            raise ValueError('expected action rows')
        for entry in spec['actions']:
            if not isinstance(entry,list) or len(entry)!=5:
                raise ValueError('expected [mode,action,cost,replies,next]')
            src,op,cost,read,dest=entry
            if (not all(isinstance(i,str) and i for i in (src,op)) or
                    not natural(cost) or self.price.setdefault(op,cost)!=cost):
                raise ValueError('expected named action and fixed positive price')
            group=self.moves.setdefault(src,{})
            if op in group:
                raise ValueError('duplicate action in this mode')
            group[op]=(vector(read,n),successors(dest))
        if not spec['actions']:
            self.moves['@']={}
        if spec['actions'] or 'start' in spec:
            for group in list(self.moves.values())+[{0:(None,self.start)}]:
                for _,dest in group.values():
                    if any(k not in self.moves for k in dest):
                        raise ValueError('unknown next mode, use null to stop')

    def observe(self,state,op):
        parts = defaultdict(list)
        for i,mode in state:
            if op is None:
                read,dest=self.given,self.start
            else:
                if op not in self.moves[mode]:
                    raise ValueError('operation invalid for a possible mode')
                read,dest=self.moves[mode][op]
            parts[token(read[i])].append((i,dest[i]))
        return [(json.loads(key),tuple(group)) for key,group in sorted(parts.items())]

    def trace(self,tree):
        """Execute a whole public plan. No lookup of an unknown world ID."""
        paths = [None] * len(self.worlds)
        def visit(state,t,prefix,initial):
            if not initial and t is None:
                for i,_ in state:
                    paths[i]=prefix
                return 0
            if not isinstance(t,list) or len(t)!=2 or not isinstance(t[1],list):
                raise ValueError('invalid plan')
            op,arms=t
            if (not (op is None if initial else isinstance(op,str) and op in self.price)
                    or any(not isinstance(a,list) or len(a)!=2 for a in arms)):
                raise ValueError('invalid choice')
            parts=self.observe(state,op)
            if [token(a[0]) for a in arms]!=[token(v) for v,_ in parts]:
                raise ValueError('changed, missing or extra branch')
            return (0 if initial else self.price[op])+max(
                visit(g,arm[1],prefix+(k,),False)
                for k,((_,g),arm) in enumerate(zip(parts,arms)))
        cost=visit(tuple(enumerate(self.start)),tree,(),True)
        if cost>self.budget:
            raise ValueError("budget exceeded")
        return labels(paths),cost

    def compile(self):
        attempts=0
        def combine(state,op,budget,out):
            nonlocal attempts
            price=0 if op is None else self.price[op]
            groups=self.observe(state,op)
            choices=[solve(st,budget-price) for _,st in groups]
            for config in product(*(menu.items() for menu in choices)):
                attempts+=1
                if attempts>2000000:
                    raise ValueError('over two million plan combinations, restrict the instance')
                code={}
                arms=[]
                cost=0
                for k,((value,st),(p,(sub,child))) in enumerate(zip(groups,config)):
                    cost=max(cost,sub)
                    for (i,_),block in zip(st,p):
                        code[i]=(k,block)
                    arms.append([value,child])
                part=labels(code[i] for i,_ in state)
                cost+=price
                if part not in out or out[part][0]>cost:
                    out[part]=(cost,[op,arms])

        @lru_cache(None)
        def solve(state,budget):
            zero=(0,)*len(state)
            out={zero:(0,None)}
            if budget and len(state)>1:
                common=set.intersection(*(set(self.moves[k]) for _,k in state))
                for op in sorted(common):
                    if self.price[op]>budget:
                        continue
                    # A return to the very same belief with no observation
                    # costs strictly more than omitting this action.
                    parts=self.observe(state,op)
                    if len(parts)==1 and parts[0][1]==state:
                        continue
                    combine(state,op,budget,out)
            return pareto(out)

        pool={}
        try:
            combine(tuple(enumerate(self.start)),None,self.budget,pool)
        except RecursionError:
            raise ValueError('plan too deep, restrict the price budget') from None
        plans=[]
        for p,(cost,t) in pareto(pool).items():
            if self.trace(t)!=(p,cost):
                raise ValueError('compiled plan failed replay')
            plans.append(dict(part=list(p),cost=cost,tree=t))
        return dict(worlds=self.worlds,budget=self.budget,plans=plans,
                    states=solve.cache_info().currsize,combinations=attempts)


def reach(spec):
    return Experiment(spec).compile()


def frontier(result,cap=None):
    n=len(names(result['worlds']))
    limit=natural(result['budget'])
    if cap is None:
        cap=limit
    if natural(cap)>limit:
        raise ValueError('cannot extrapolate past the compiled budget')
    out={}
    for j,plan in enumerate(result['plans']):
        p=partition(vector(plan['part'],n))
        cost=natural(plan['cost'])
        if cost<=cap and (p not in out or cost<result['plans'][out[p]]['cost']):
            out[p]=j
    if not any(not result['plans'][j]['cost'] for j in out.values()):
        raise ValueError('missing zero-cost plan')
    return {q:j for q,j in out.items() if not any(p!=q and refines(p,q) for p in out)}


def score(result,task,weights=None):
    n=len(names(result['worlds']))
    task=partition(vector(task,n))
    w=[1]*n if weights is None else vector(weights,n)
    if not all(type(a)==int and a>0 for a in w):
        raise ValueError("positive integer weights required")
    def error(j,plan):
        cuts=defaultdict(lambda:defaultdict(int))
        for a,b,t in zip(vector(plan['part'],n),task,w):
            cuts[token(a)][b]+=t
        return (sum(w)-sum(max(row.values()) for row in cuts.values()),natural(plan['cost']),j)
    miss,cost,j=min(error(j,p) for j,p in enumerate(result['plans']))
    return dict(possible=not miss, loss=miss, total=sum(w),cost=cost,index=j)


def span(parts):
    """Indicator of the union of all tasks computable from these partitions.

    Each dictionary entry (p,c) contributes c times the indicator of being
    constant on every block of p. Multiply by another indicator via join.
    """
    coeff={}
    for p in parts:
        if any(q!=p and refines(q,p) for q in parts):
            continue
        delta=defaultdict(int)
        delta[p]+=1
        for q,c in coeff.items():
            delta[join(p,q)]-=c
        for r,c in delta.items():
            coeff[r]=coeff.get(r,0)+c
            if not coeff[r]:
                del coeff[r]
        if len(coeff)>150000:
            raise ValueError('join closure too large, compare fewer actions')
    return coeff


def spectrum(n,coeff):
    """Unlabelled tasks, by the number of nonempty answer classes."""
    a=[0]*(n+1)
    for p,c in coeff.items():
        a[len(set(p))]+=c
    s=[1]+[0]*n
    hist=[0]*(n+1)
    for b in range(1,n+1):
        s=[0]+[s[j-1]+j*s[j] for j in range(1,n+1)]
        for j in range(1,b+1):
            hist[j]+=s[j]*a[b]
    return hist[1:]


def common(old,p):
    hits=defaultdict(int)
    for q,c in old.items():
        hits[join(p,q)]+=c
    return hits


def witness(p,k,old):
    """Merge two labels while some separating k-task survives below p."""
    def admits(r):
        overlap=common(old,r)
        overlap[r]-=1
        return spectrum(len(p),overlap)[k-1]<0
    if len(set(p))<k or not admits(p):
        return None
    while len(set(p))>k:
        for i,j in combinations(sorted(set(p)),2):
            r=labels(i if a==j else a for a in p)
            if admits(r):
                p=r
                break
        else:
            raise ValueError('count and witness disagree')
    return p


def contrast(old,new,options=None):
    """Find the least number of decisions needed to expose a missing skill."""
    if old['worlds']!=new['worlds']:
        raise ValueError('require the identical ordered list of worlds')
    opt={} if options is None else options
    if not isinstance(opt,dict) or set(opt)-{'weights','cap'}:
        raise ValueError('unknown contrast option')
    n=len(old['worlds'])
    cap=opt.get('cap')
    a,b=frontier(old,cap),frontier(new,cap)
    ca,cb=span(a),span(b)
    both=span({**a,**b})
    ha,hb,union=(spectrum(n,c) for c in (ca,cb,both))
    more=[z-x for x,z in zip(ha,union)]
    loss=[z-y for y,z in zip(hb,union)]
    record=dict(worlds=old['worlds'],old=ha,new=hb,gain=more,lost=loss,
                matched=not any(more) and not any(loss),
                limits=[cap if cap is not None else s['budget'] for s in (old,new)],
                width=[len(a),len(b)],test=None)
    if not any(more):
        return record
    k=next(j for j,v in enumerate(more,1) if v)
    q=next(q for p in b if (q:=witness(p,k,ca)) is not None)
    fail=[]
    for p,index in a.items():
        i,j=next((i,j) for i,j in combinations(range(n),2) if p[i]==p[j] and q[i]!=q[j])
        fail.append([index,old['worlds'][i],old['worlds'][j]])
    merged=[]
    for i,j in combinations(range(k),2):
        cut=labels(i if v==j else v for v in q)
        index=next(index for p,index in a.items() if refines(p,cut))
        merged.append([i,j,index])
    def scored(menu):
        choices=[j for j,t in enumerate(menu['plans']) if cap is None or t['cost']<=cap]
        r=score(dict(menu,plans=[menu['plans'][j] for j in choices]),list(q),opt.get('weights'))
        r['index']=choices[r['index']]
        return r
    before,after=scored(old),scored(new)
    if before['possible'] or not after['possible']:
        raise ValueError('separation witness failed')
    record['test']=dict(labels=list(q),classes=k,blocked=fail,merge=merged,
                        before=before,after=after,tree=new['plans'][after['index']]['tree'])
    return record


def coalitions(methods,limit=12000):
    """One smallest-arity question per nonconstant feasibility vector.

    Start at the identity partition. To add a missing method, take the
    least common coarsening with one of its strongest experiments. For
    any target decision that method can perform, a suitable step stays
    finer than the target. Each step strictly enlarges the yes-set.
    """
    if not methods or any(s['worlds']!=methods[0]['worlds'] for s in methods):
        raise ValueError('expected methods on common worlds')
    menus=[tuple(frontier(x)) for x in methods]
    n=len(methods[0]['worlds'])
    def signature(p):
        return tuple(any(refines(r,p) for r in menu) for menu in menus)
    @lru_cache(None)
    def forbidden(bits):
        return span({r for i,menu in enumerate(menus) if not bits[i] for r in menu})
    seen=set()
    todo=[tuple(range(n))]
    out={}
    while todo:
        p=todo.pop()
        if p in seen:
            continue
        seen.add(p)
        if len(seen)>limit:
            raise ValueError('too many common decisions, compare fewer methods')
        mask=signature(p)
        if all(mask):
            continue
        if any(mask) and (mask not in out or len(set(out[mask]))>2):
            neg=forbidden(mask)
            counts=common(neg,p)
            counts[p]-=1
            k=next(i for i,v in enumerate(spectrum(n,counts),1) if v<0)
            if mask not in out or k<len(set(out[mask])):
                question=witness(p,k,neg)
                if question is None or signature(question)!=mask:
                    raise ValueError('common decision did not survive reconstruction')
                out[mask]=question
        for i,menu in enumerate(menus):
            if not mask[i]:
                for r in menu:
                    q=join(p,r)
                    if q not in seen:
                        todo.append(q)
    return out


def examine(methods,options):
    """A new input experiment whose worlds are executable methods.

    The starting interface sees pairwise separations and the count by
    arity. New questions test an actual decision task shared by all methods.
    One trial means running one assessment, not a primitive read.
    """
    if (not isinstance(options,dict) or set(options)-{'names','budget','given','side','arity'}
            or not {'names','budget'}<=options.keys()):
        raise ValueError('expected method names and budget')
    side=options.get('side','global')
    if side not in ('global','first','last','both'):
        raise ValueError('choose global, first, last or both directions')
    ids=names(options['names'])
    if type(options.get('given',True))!=bool:
        raise ValueError('given must be Boolean')
    if len(ids)!=len(methods) or len(ids)<2 or any(m['worlds']!=methods[0]['worlds'] for m in methods):
        raise ValueError('need at least two methods on identical worlds')
    n=len(methods[0]['worlds'])
    given=[]
    probes={}
    for method in methods:
        parts=frontier(method)
        pairs=[int(any(p[i]!=p[j] for p in parts)) for i,j in combinations(range(n),2)]
        given.append([pairs,spectrum(n,span(parts))])
    if side=='global':
        probes.update((t,list(bits)) for bits,t in coalitions(methods).items())
    for i,j in (() if side=='global' else combinations(range(len(ids)),2)):
        if given[i]!=given[j] and options.get('given',True):
            continue
        orders=[(i,j),(j,i)]
        for a,b in (orders[::-1] if side=='last' else orders):
            t=contrast(methods[a],methods[b])['test']
            if t:
                probes[tuple(t['labels'])]=[score(m,t['labels'])['possible'] for m in methods]
                if side!='both':
                    break
    cap=natural(options.get('arity',n))
    actions=[['@',token(q),1,v,'@'] for q,v in sorted(probes.items()) if len(set(q))<=cap]
    spec=dict(worlds=ids,budget=natural(options['budget']),actions=actions)
    if options.get('given',True):
        spec['given']=given
    return spec
