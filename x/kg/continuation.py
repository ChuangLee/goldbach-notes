"""Use one finite reachable basis on either side of an observation problem.

worlds: the rows are arbitrary finite words. Choose a few output totals
which, with the others, determine the target total on every mixture.
questions: each word is an experiment on a fresh copy of the same mixture.
Find the least uniform depth that suffices, or rivals for every depth.
"""
from collections import deque

from quotient import Span,add,number
import mixtures


def mapping(x):
    if not isinstance(x,dict) or any(not isinstance(k,str) or not k for k in x):
        raise ValueError('expected a named map')
    return x


def vector(v):
    return {k:x for k,z in mapping(v).items() if (x:=number(z))}


def cols(data):
    return {k:vector(v) for k,v in sorted(mapping(data).items())}


def step(x,M):
    y={}
    for i,v in x.items():
        add(y,M.get(i,{}),v)
    return y


def coded(x):
    return {k:str(v) for k,v in x.items() if v}


def close(starts,moves):
    # BFS preserves the shortest uniform depth. Each dependent extension
    # gets a relation to original words at most as long, never to free data.
    queue=deque((None,k,v) for k,v in starts.items())
    s=Span()
    vectors={}
    words={}
    links=[]
    while queue:
        parent,a,x=queue.popleft()
        k='w'+str(len(words))
        if s.insert(k,x):
            words[k]=[a] if parent is None else words[parent]+[a]
            vectors[k]=x
            links.append([parent,a,{k:'1'}])
            for b,M in moves.items():
                queue.append((k,b,step(x,M)))
        else:
            rest,mix=s.reduce(x)
            if rest:
                raise ArithmeticError('inconsistent linear dependence')
            links.append([parent,a,coded(mix)])
    return words,vectors,links


def condition(outputs,fees):
    if not fees.keys()<=outputs.keys():
        raise ValueError('unknown priced report')
    return [k for k in outputs if k not in fees]


def solve(data):
    common={'mode','starts','moves','outputs','goal'}
    if not isinstance(data,dict) or not common<=data.keys() or data['mode'] not in ('worlds','questions'):
        raise ValueError('expected mode, starts, moves, outputs, goal')
    starts=cols(data['starts'])
    moves={k:cols(v) for k,v in sorted(mapping(data['moves']).items())}
    outputs=cols(data['outputs'])
    if not starts or not outputs:
        raise ValueError('provide at least one start and one output')
    goal=vector(data['goal'])
    isworld=data['mode']=='worlds'
    allowed='cost' if isworld else 'known'
    if set(data)-common-{allowed}:
        raise ValueError('unexpected input for mode')
    words,V,links=close(starts,moves)
    record=dict(mode=data['mode'],words=words,transitions=links,rank=len(V))
    # Zero starts and every subsequent zero give no obligation in world mode.
    address=V or {'zero':{}}
    if isworld:
        fees=mapping(data.get('cost',{}))
        old=condition(outputs,fees)
        mat={key:coded({j:mixtures.value(v,y) for j,y in outputs.items()})
             for key,v in address.items()}
        t={k:str(mixtures.value(v,goal)) for k,v in address.items()}
        plan=mixtures.solve(dict(rows=mat,known=old,cost=fees),t)
        first=None
        witness=None
        prefix=Span()
        for k in words:
            row=vector(mat[k])
            diff,rep=prefix.reduce(row)
            if not diff and sum(a*number(t[i]) for i,a in rep.items())!=number(t[k]):
                first=len(words[k])-1
                restricted={j:mat[j] for j,w in words.items() if len(w)-1<=first}
                proof=mixtures.solve(dict(rows=restricted,known=list(outputs)),
                                     {j:t[j] for j in restricted})
                witness=proof['cuts'][-1]
                break
            prefix.insert(k,row)
        return dict(**record,decision=plan,first_failure=first,first_rivals=witness)
    if data['goal'].keys()!=outputs.keys():
        raise ValueError('goal must name every mixture coordinate')
    base=cols(data.get('known',{}))
    if any(set(col)-outputs.keys() for col in base.values()) or set(base)&words.keys():
        raise ValueError('invalid static report')
    observed={k:{j:x for j,col in outputs.items() if (x:=mixtures.value(col,v))}
              for k,v in V.items()}
    s=Span()
    for k,v in base.items():
        s.insert(k,v)
    depth=-1
    use=list(base)
    prior=s.reduce(goal)[0]
    if prior:
        depth=None
        for k,v in observed.items():
            s.insert(k,v)
            use.append(k)
            if not s.reduce(goal)[0]:
                depth=len(words[k])-1
                break
    def replay(which):
        table={**base,**observed}
        rows={i:coded({k:table[k][i] for k in which if i in table[k]}) for i in outputs}
        return mixtures.solve(dict(rows=rows,known=which),data['goal'])
    plan=replay(use)
    if plan['possible']!=(depth is not None):
        raise ArithmeticError('inconsistent decision')
    # -1 means that the static reports already suffice, 0 permits starts.
    out=dict(**record,decision=plan,depth=depth)
    if depth is not None and depth>=0:
        smaller=replay(list(base)+[k for k,w in words.items() if len(w)-1<depth])
        if smaller['possible']:
            raise ArithmeticError('decision was available earlier')
        out['shorter']=smaller['cuts'][-1]
    return out
