"""Finite observable equality relative to an action alphabet.

A state is [readout, {action: [price, next_state]}]. Distinct prices and
distinct sets of enabled actions are observable. Terminal failure and a
missing action are different. Keep the original ID -> class map and the
shortest separating continuations requested by the caller.
"""
from collections import deque
import json


def token(v):
    return json.dumps(v,ensure_ascii=False,allow_nan=False,sort_keys=True,separators=(',',':'))


def prepare(data,actions):
    states=data['states']
    if not isinstance(states,dict) or not states or len(states)>8192:
        raise ValueError('expected 1..8192 named states')
    names=set(states)
    if not all(type(k) is str and k for k in names):
        raise ValueError('empty state name')
    if actions is not None and (not isinstance(actions,list) or
                                not all(type(a) is str for a in actions) or len(set(actions))!=len(actions)):
        raise ValueError('expected distinct action names')
    alphabet=set()
    edges={}
    for k in sorted(states):
        row=states[k]
        if not isinstance(row,list) or len(row)!=2 or not isinstance(row[1],dict):
            raise ValueError('expected readout and choices at '+k)
        edges[k]={}
        for a,e in sorted(row[1].items()):
            if (type(a) is not str or not a or not isinstance(e,list) or len(e)!=2 or
                    type(e[1]) is not str or e[1] not in names):
                raise ValueError('invalid transition at '+k)
            alphabet.add(a)
            if actions is None or a in actions:
                edges[k][a]=e
    if actions is not None and set(actions)-alphabet:
        raise ValueError('unknown action '+str(sorted(set(actions)-alphabet)))
    pairs=data.get('pairs',[])
    if (not isinstance(pairs,list) or len(pairs)>8192 or
            any(not isinstance(p,list) or len(p)!=2 or any(k not in states for k in p) for p in pairs)):
        raise ValueError('expected pairs of states')
    return {k:states[k][0] for k in edges},edges,pairs


def witness(read,edges,i,j):
    """Breadth first in the product, comparing endpoints at the same depth.
    A differing transition is a one-action experiment, not a zero-length one.
    """
    todo=deque([(i,j,[])])
    seen={(i,j)}
    while todo:
        u,v,word=todo.popleft()
        if u is None:
            return dict(path=word,**v)
        if token(read[u])!=token(read[v]):
            return dict(path=word,kind='read',values=[read[u],read[v]])
        for a in sorted(set(edges[u])|set(edges[v])):
            left,right=edges[u].get(a),edges[v].get(a)
            if left is None or right is None:
                return_later=dict(kind='enabled',values=[left is not None,right is not None])
            elif token(left[0])!=token(right[0]):
                return_later=dict(kind='price',values=[left[0],right[0]])
            else:
                pair=(left[1],right[1])
                if pair[0]!=pair[1] and pair not in seen:
                    if len(seen)>=200000:
                        raise ValueError('pair search exceeds limit')
                    todo.append((*pair,word+[a]))
                    seen.add(pair)
                continue
            todo.append((None,return_later,word+[a]))
    return None


def quotient(data,actions=None):
    read,edges,pairs=prepare(data,actions)
    def partition(signatures):
        blocks={}
        return {k:blocks.setdefault(sig,len(blocks)) for k,sig in signatures}
    blocks=partition((k,token(v)) for k,v in read.items())
    depth=[len(set(blocks.values()))]
    labels={k:tuple((a,token(p),dest) for a,(p,dest) in e.items()) for k,e in edges.items()}
    while True:
        after=partition((k,(blocks[k],tuple((a,p,blocks[j]) for a,p,j in labels[k]))) for k in read)
        if after==blocks:
            break
        blocks=after
        depth.append(len(set(blocks.values())))
    model={}
    classes={}
    for k,i in blocks.items():
        name=str(i)
        classes[k]=name
        model.setdefault(name,[read[k],{a:[p,str(blocks[j])] for a,(p,j) in edges[k].items()}])
    tests=[None if blocks[x]==blocks[y] else witness(read,edges,x,y) for x,y in pairs]
    if any((blocks[x]==blocks[y])!=(t is None) for (x,y),t in zip(pairs,tests)):
        raise ValueError('partition and witnesses disagree')
    return dict(depth=depth,classes=classes,states=model,tests=tests)
