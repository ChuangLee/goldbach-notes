"""Choose an executable projection and its required public addresses from examples.

Supervision consists of a *decision* made by a more expensive procedure.
The decision can be wrong. Certificates consume the original observations.
"""
from collections import Counter
from itertools import product

import congruent


SIZES=(8,16,32,64,128,256,512)


def read(case,nu,nl):
    if (not isinstance(case,dict) or set(case)!={'range','minimum','upper','lower'}
            or any(len(case[k])<n for k,n in [('upper',nu),('lower',nl)])):
        raise ValueError('insufficient public observations')
    def hist(seq,d):
        out=[0]*d
        for a in seq:
            if type(a) is not int:
                raise ValueError('integer address expected')
            out[a%d]+=1
        return out
    profiles=[[d,hist(case['upper'][:nu],d),hist(case['lower'][:nl],d)] for d in range(3,32)]
    return dict(range=case['range'],minimum=case['minimum'],profiles=profiles)


def predict(program,case):
    view,nu,nl=program
    if view=='constant' and nu==nl==0:
        r=congruent.solve(dict(range=case['range'],minimum=case['minimum'],profiles=[]))
    elif view in ('support','frequency') and nu in SIZES and nl in SIZES:
        r=congruent.solve(read(case,nu,nl),{'view':'support'} if view=='support' else None)
    else:
        raise ValueError('invalid program')
    r['cost']['histogram']=29*(nu+nl)
    r['cost']['addresses']=nu+nl
    return r


def learn(examples,p=None):
    if p is not None or not isinstance(examples,list) or not examples:
        raise ValueError('expected nonempty training array')
    scores=[]
    total=Counter()
    for word in [('constant',0,0),*product(('frequency','support'),SIZES,SIZES)]:
        loss=[]
        cost=Counter()
        for i,(case,key) in enumerate(examples):
            result=predict(word,case)
            cost.update(result['cost'])
            if result['range'][2:]!=key:
                loss.append(i)
        total.update(cost)
        scores.append((len(loss),sum(cost.values()),word,loss,dict(cost)))
    order=sorted(scores)
    n,price,chosen,lost,cost=order[0]
    return dict(program=list(chosen),errors=lost,examples=len(examples),trials=len(scores),
                fits=sum(not a for a,*_ in scores),cost=cost,training=dict(total),
                alternatives=[[list(w),err,c] for err,c,w,_,_ in order[1:5]])
