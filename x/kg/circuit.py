"""Reuse all binary, unit-cost question partitions across unrelated objectives.
The compact bottom-up program uses NumPy only for parallel evaluation.
"""
from collections import namedtuple

import inquire


Gate=namedtuple('Gate','ask zero one')


class Circuit:
    def __init__(self,rows):
        q=inquire.Questions(rows)
        if (q.n>64 or any(type(v)!=int or v not in (0,1) for r in rows for v in r)
                or len({tuple(r) for r in rows})!=q.n):
            raise ValueError('expected 1..64 distinct binary observations')
        self.rows=rows
        self.n=q.n
        self.k=q.k
        self.sets=[]
        self.gates=[]
        ids={}
        def number(mask):
            if mask not in ids:
                gates=[]
                for price,j,arms in q.cuts(mask):
                    assert price==1
                    child=dict(arms)
                    gates.append(Gate(j,number(child['0']),number(child['1'])))
                ids[mask]=len(ids)
                self.sets.append(mask)
                self.gates.append(sorted(gates))
            return ids[mask]
        self.root=number((1<<self.n)-1)
        self.edges=sum(map(len,self.gates))

    def batch(self,instances):
        try:
            import numpy as np
        except ImportError as error:
            raise ValueError('batch policy generation requires NumPy') from error
        v=len(self.gates)
        t=len(instances)
        if not t or v*t>8_000_000:
            raise ValueError('expected a nonempty batch, up to eight million state assignments')
        masks=np.zeros((v,t),dtype=np.uint64)
        mass=np.zeros((v,t),dtype=np.int32)
        cost=np.zeros_like(mass)
        depth=np.zeros((v,t),dtype=np.int16)
        choose=np.full((v,t),-1,dtype=np.int16)
        freq=[]
        classes=[]
        # The bit number denotes an action equivalence class within one task.
        for r in instances:
            w=r.get('weights',[1]*self.n)
            y=r['labels']
            if (len(w)!=self.n or len(y)!=self.n or any(type(a)!=int or a<0 for a in w)
                    or not 0<sum(w)<=1_000_000):
                raise ValueError('expected integer frequencies of total mass 1..1000000')
            loc={}
            classes.append([1<<loc.setdefault(inquire.key(u),len(loc)) if a else 0 for u,a in zip(y,w)])
            freq.append(w)
        freq=np.array(freq,dtype=np.int32).T
        classes=np.array(classes,dtype=np.uint64).T
        for i,ops in enumerate(self.gates):
            if not ops:
                j=self.sets[i].bit_length()-1
                mass[i],masks[i]=freq[j],classes[j]
                continue
            _,a,b=ops[0]
            mass[i]=mass[a]+mass[b]
            m=masks[i]=masks[a]|masks[b]
            live=(m&(m-np.uint64(1)))!=0
            if not live.any():
                continue
            best=np.full(t,2_000_000_000,dtype=np.int32)
            worst=np.zeros(t,dtype=np.int16)
            choice=choose[i]
            for j,a,b in ops:
                c=cost[a]+cost[b]
                h=np.maximum(depth[a],depth[b])
                take=(c<best)|((c==best)&(h<worst))
                best=np.where(take,c,best)
                worst=np.where(take,h,worst)
                choice[:]=np.where(take,j,choice)
            choice[~live]=-1
            cost[i]=np.where(live,best+mass[i],0)
            depth[i]=np.where(live,worst+1,0)
        # Emit the selected branches, not all the rejected subprograms.
        gates=[{g.ask:(g.zero,g.one) for g in ops} for ops in self.gates]
        def render(i,k):
            j=int(choose[i,k])
            if j<0:
                r=instances[k]
                w=r.get('weights')
                a=next(h for h in inquire.members(self.sets[i]) if w is None or w[h])
                return {'out':r['labels'][a]}
            arms=[[b,render(h,k)] for b,h in enumerate(gates[i][j])]
            return dict(ask=j,cost=1,arms=arms)
        root=self.root
        return [dict(collision=None,tree=render(root,k),mass=int(mass[root,k]),loss=int(cost[root,k]),
                     worst=int(depth[root,k])) for k in range(t)]


def solve(data):
    return Circuit(data['rows']).batch(data['instances'])
