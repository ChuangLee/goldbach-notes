"""Synthesize public observations that let a bounded strategy finish.

New measurements are read together on the initial state, before the
old interactive procedure.  Prices for the two phases are kept apart.
"""
from collections import defaultdict
from functools import lru_cache
from itertools import combinations, combinations_with_replacement
from math import comb, prod

import ability
import panel


def words(data):
    """Counts for conjunctions of positive bits. Port zero is the low bit.

    Column generation consumes only public cell counts under each candidate.
    No decision labels enter it. A sum is one observation; tie cost is order.
    """
    if (not isinstance(data,dict) or not {'ports','tables'} <= data.keys()
            or set(data)-{'ports','tables','min','max'}):
        raise ValueError('expected ports, tables, optional min and max order')
    ports=ability.names(data['ports'])
    d=len(ports)
    lo=ability.natural(data.get('min',0))
    hi=ability.natural(data.get('max',d))
    tables=data['tables']
    if (not isinstance(tables,list) or not tables or not lo<=hi<=d or
            any(not isinstance(t,list) or len(t)!=1<<d
                or any(type(v)!=int or v<0 for v in t) for t in tables)):
        raise ValueError('expected one nonnegative count per cell and a valid order range')
    rows=[t.copy() for t in tables]
    for row in rows:
        for i in range(d):
            b=1<<i
            for x in range(1<<d):
                if not x&b:
                    row[x]+=row[x|b]
    tests=[]
    for order in range(lo,hi+1):
        for subset in combinations(range(d),order):
            mask=sum(1<<i for i in subset)
            name=ability.token([ports[i] for i in subset])
            tests.append([name,[r[mask] for r in rows],order])
    return tests


def stars(data):
    """Reuse an address across several reads of the same multiset.

    rows[w] = [[multiplicity, [degrees by color]], ...] in world w.
    Degree 0/1 for every color specializes to Boolean conjunctions.
    """
    if not isinstance(data,dict) or set(data)!={'ports','rows','max'}:
        raise ValueError('expected ports, rows and max order')
    ports=ability.names(data['ports'])
    limit=ability.natural(data['max'])
    if not isinstance(data['rows'],list) or not data['rows']:
        raise ValueError('expected rows for each world')
    biggest=[0]*len(ports)
    for table in data['rows']:
        if not isinstance(table,list):
            raise ValueError('expected an array of weighted vertices')
        for entry in table:
            if not isinstance(entry,list) or len(entry)!=2:
                raise ValueError('expected [multiplicity,degree vector]')
            weight,degree=entry
            ability.natural(weight)
            for i,x in enumerate(ability.vector(degree,len(ports))):
                biggest[i]=max(biggest[i],ability.natural(x))
    hi=min(limit,sum(biggest))
    if comb(len(ports)+hi,hi)>100000:
        raise ValueError('too many multi-indices, restrict colors or degree')
    out=[]
    for order in range(hi+1):
        for code in combinations_with_replacement(range(len(ports)),order):
            needs=[(i,code.count(i)) for i in sorted(set(code))]
            if any(biggest[i]<c for i,c in needs):
                continue
            values=[sum(w*prod(comb(d[i],c) for i,c in needs)
                        for w,d in table) for table in data['rows']]
            out.append([ability.token([ports[i] for i in code]),values,order])
    return out


def search(spec,task,tests):
    """Counterexample-guided set cover, including non-pairwise failures.

    Each iteration either supplies a complete strategy or adds an
    inclusion-minimal losing set.  A question must split that set.
    """
    machine=ability.Experiment(spec)
    names=machine.worlds
    n=len(names)
    values=ability.partition(ability.vector(task,n))
    if not isinstance(tests,list):
        raise ValueError('expected a list of [name,replies,load]')
    reads={}
    load={}
    for row in tests:
        if not isinstance(row,list) or len(row)!=3:
            raise ValueError('expected [name,replies,load]')
        name,answers,price=row
        if not isinstance(name,str) or not name or name in reads:
            raise ValueError('expected a fresh question name')
        reads[name]=ability.partition(ability.vector(answers,n))
        load[name]=ability.natural(price)
    base=ability.partition(machine.given)

    @lru_cache(None)
    def policy(state,left):
        """Cheapest worst path for the specified task on a restricted group."""
        if len({values[i] for i,_ in state})==1:
            return 0,None
        best=None
        common=set.intersection(*(set(machine.moves[m]) for _,m in state))
        for op in sorted(common,key=lambda k:(machine.price[k],k)):
            price=machine.price[op]
            if price>left or (best and price>=best[0]):
                continue
            parts=machine.observe(state,op)
            if len(parts)==1 and parts[0][1]==state:
                continue
            branches=[]
            worst=0
            for v,st in parts:
                child=policy(st,left-price)
                if child is None:
                    break
                worst=max(worst,child[0])
                branches.append([v,child[1]])
            else:
                option=price+worst,[op,branches]
                if best is None or option[0]<best[0]:
                    best=option
        return best

    def solve(group):
        return policy(tuple((i,machine.start[i]) for i in group),machine.budget)

    def summary():
        return dict(worlds=names,cuts=cuts,history=history,generated=len(tests),
                    types=len(set(reads.values())),states=policy.cache_info().currsize)
    masks={k:0 for k in reads}
    cuts,history=[],[]
    while True:
        selected,_=panel.cover(list(masks.values()),list(masks),len(cuts),list(load.values()))
        history.append(selected)
        signal=[[base[i],*[reads[k][i] for k in selected]] for i in range(n)]
        groups=defaultdict(list)
        for i,message in enumerate(signal):
            groups[ability.token(message)].append(i)
        branches=[]
        for key,group in sorted(groups.items()):
            sol=solve(group)
            if sol is None:
                break
            branches.append([signal[group[0]],sol[1]])
        else:
            # Retain the public codebook for typed raw replies. The strategy
            # only sees normalized messages, never source names or decisions.
            expanded=dict(spec,given=signal)
            tree=[None,branches]
            part,price=ability.Experiment(expanded).trace(tree)
            if not ability.refines(part,values):
                raise ValueError('strategy replay failed')
            outputs={}
            for i,v in enumerate(part):
                outputs.setdefault(v,task[i])
            return dict(summary(),possible=True,query=selected,calls=len(selected),
                        load=sum(load[k] for k in selected),cost=price,part=list(part),
                        tree=tree,answers=list(outputs.values()),machine=expanded,
                        codebook={k:encode for k,encode,_ in tests if k in selected},
                        original=machine.given)
        # Ability is hereditary on a set of possible starts. Even an operation
        # that becomes safe only after this restriction is available in solve().
        bad=group[:]
        for i in group:
            smaller=[j for j in bad if j!=i]
            if smaller and solve(smaller) is None:
                bad=smaller
        bit=1<<len(cuts)
        cuts.append([names[i] for i in bad])
        changed=False
        for key,p in reads.items():
            if any(p[i]!=p[bad[0]] for i in bad):
                masks[key]|=bit
                changed=True
        if not changed:
            return dict(summary(),possible=False,unsplit=cuts[-1])


def run(data):
    if (not isinstance(data,dict) or not {'system','task'}<=data.keys()
            or set(data)-{'system','task','tests','counts','stars'}
            or ('counts' in data and 'stars' in data)):
        raise ValueError('expected system, task, optional tests and counts or stars')
    tests=data.get('tests',[])
    if not isinstance(tests,list):
        raise ValueError('tests must be an array')
    if 'counts' in data:
        tests=tests+words(data['counts'])
    if 'stars' in data:
        tests=tests+stars(data['stars'])
    try:
        return search(data['system'],data['task'],tests)
    except RecursionError:
        raise ValueError('search too deep, reduce the experiment') from None

def respond(result,transcript):
    """Advance a synthesized strategy using public replies alone.

    The first packet is [original given, {new question:raw answer}].
    Subsequent packets are raw replies in the order of questions asked.
    """
    if (not isinstance(result,dict) or not result.get('possible')
            or not isinstance(transcript,list)):
        raise ValueError('expected a successful repair and a list of replies')
    if not transcript:
        return dict(initial=result['query'])
    first=transcript[0]
    if (not isinstance(first,list) or len(first)!=2 or not isinstance(first[1],dict)
            or set(first[1])!=set(result['query'])):
        raise ValueError('first reply must include the original signal and all new reads')
    machine=ability.Experiment(result['machine'])
    tree=result['tree']
    partition,_=machine.trace(tree)
    if list(partition)!=result['part'] or len(set(partition))!=len(result['answers']):
        raise ValueError('inconsistent decision tree')
    def code(row,value):
        keys=list(map(ability.token,row))
        index=keys.index(ability.token(value)) if ability.token(value) in keys else None
        if index is None:
            raise ValueError('reply outside the model')
        return ability.labels(keys)[index]
    message=[code(result['original'],first[0])]
    for k in result['query']:
        message.append(code(result['codebook'][k],first[1][k]))
    state=tuple(enumerate(machine.start))
    spent=0
    for value in [message,*transcript[1:]]:
        if tree is None:
            raise ValueError('transcript continues after a decision')
        op,branches=tree
        if op is not None:
            spent+=machine.price[op]
        possibilities=machine.observe(state,op)
        for (v,group),(_,next_tree) in zip(possibilities,branches,strict=True):
            if ability.token(v)==ability.token(value):
                state,tree=group,next_tree
                break
        else:
            raise ValueError('no jointly possible replies')
    if tree is not None:
        return dict(ask=tree[0],price=machine.price[tree[0]],spent=spent)
    return dict(answer=result['answers'][partition[state[0][0]]],spent=spent)
