"""Learn which observations suffice to choose one acceptable action.

Do not choose a single target per row while learning. A block with no
common decision can require three or more jointly incompatible rows.
Each such obstruction supplies a necessary disjunction of observations.
"""
import json
from functools import reduce
from operator import and_

import delta


def atom(x):
    # Distinguish false, 0, null, strings and composite observations.
    return json.dumps(x,sort_keys=True,ensure_ascii=False,allow_nan=False,separators=(',',':'))


def names(xs):
    return isinstance(xs,list) and all(isinstance(x,str) and x for x in xs) and len(xs)==len(set(xs))


def shrink(rows,full):
    # Rows are (id, observation, mask). Leave an inclusion-minimal conflict.
    keep=list(rows)
    for i in reversed(range(len(keep))):
        if not reduce(and_,(row[2] for j,row in enumerate(keep) if i!=j),full):
            keep.pop(i)
    return keep


def inspect(rows,selected,full):
    groups={}
    for row in rows:
        cell=tuple(row[1][j] for j in selected)
        common,chain=groups.get(cell,(full,[]))
        new=common&row[2]
        if new!=common:
            chain.append(row)
        if not new:
            return None,shrink(chain,full)
        groups[cell]=new,chain
    return groups,None


def solve(data,p=None):
    p={} if p is None else p
    if (not isinstance(data,dict) or set(data)!={'keys','rows'} or not names(data['keys'])
            or not isinstance(data['rows'],list) or not data['rows']
            or not isinstance(p,dict) or set(p)-{'allow'}):
        raise ValueError('expected keys, nonempty rows and optional allow')
    keys=data['keys']
    allow=p.get('allow',keys)
    if not names(allow) or not set(allow)<=set(keys):
        raise ValueError('expected distinct available keys')
    active=[j for j,k in enumerate(keys) if k in allow]
    ids=set()
    actions=set()
    for r in data['rows']:
        if (not isinstance(r,list) or len(r)!=3 or not isinstance(r[0],str) or not r[0]
                or r[0] in ids or not isinstance(r[1],list) or len(r[1])!=len(keys)
                or not names(r[2]) or not r[2]):
            raise ValueError('expected [unique id, observations, nonempty choices]')
        ids.add(r[0])
        actions.update(r[2])
    labels=sorted(actions)
    code={a:1<<i for i,a in enumerate(labels)}
    full=(1<<len(labels))-1
    rows=[(k,tuple(map(atom,x)),sum(code[a] for a in y)) for k,x,y in data['rows']]
    cuts={}
    answers={}
    def display(xs):
        return [keys[i] for i in xs]
    while True:
        for subset in delta.blocker(cuts,limit=125000):
            if subset in answers:
                continue
            selected=sorted(subset)
            partition,bad=inspect(rows,selected,full)
            if bad:
                varying=frozenset(j for j in active if any(x[j]!=bad[0][1][j] for _,x,_ in bad[1:]))
                assert not varying&subset and varying not in cuts
                ids=[k for k,x,m in bad]
                if not varying:
                    return dict(conflict=ids,rules=[])
                cuts[varying]=ids
                break
            remove={keys[j]:next(w for c,w in cuts.items() if c&subset=={j}) for j in selected}
            table=[[[json.loads(x) for x in cell],[a for a in labels if code[a]&m]]
                   for cell,(m,_) in sorted(partition.items())]
            answers[subset]=dict(read=display(selected),table=table,delete=remove)
        else:
            rules=[answers[s] for s in sorted(answers,key=lambda s:(len(s),sorted(s)))]
            return dict(conflict=None,rules=rules)


def lookup(model,p):
    if not isinstance(model,dict) or not isinstance(model.get('rules'),list) or not isinstance(p,dict):
        raise ValueError('expected options and available readings')
    out=[]
    for r in model['rules']:
        if all(k in p for k in r['read']):
            cell=atom([p[k] for k in r['read']])
            ys=next((v for x,v in r['table'] if atom(x)==cell),[])
            out.append([r['read'],ys])
    return out
