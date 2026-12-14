"""Immediate answers from copies of a smaller alphabet. Pay once per probe."""
from collections import defaultdict

from inquire import members
import minimax
import observer
import pivotal


def run(tree,read):
    """Only read(layer, inserted addresses) has access to the hidden input."""
    trace=[]
    while isinstance(tree,list):
        k,add,no,yes=tree
        answer=read(k,add)
        if type(answer) is not bool:
            raise ValueError('expected a binary reply')
        trace.append([k,add,answer])
        tree=yes if answer else no
    return dict(answers=tree,reads=trace)


def apply(layers,tree,active):
    def probe(k,add):
        extended=active.union(add)
        return all(h&extended for h in layers[k])
    return run(tree,probe)


class Table:
    """Transpose the residuals. Missing cuts after adding B are D(A) & D(B).
    The *same* signatures compress the hidden rows and the available queries.
    """
    def __init__(self,menu):
        self.menu=menu
        xs=self.xs=sorted(menu.atoms)
        if len(xs)>16:
            raise ValueError('enumerate at most 16 active addresses')
        index={x:1<<i for i,x in enumerate(xs)}
        n=1<<len(xs)
        order=sorted(range(n),key=minimax.count)
        misses=[]
        for group in menu.layers:
            hi=(1<<len(group))-1
            keep=[sum(1<<j for j,h in enumerate(group) if x not in h) for x in xs]
            v=[hi]
            for a in range(1,n):
                v.append(v[a&(a-1)]&keep[minimax.first(a)])
            misses.append(v)
        reps={}
        for s in order:
            reps.setdefault(tuple(v[s] for v in misses),s)
        if len(reps)>12000:
            raise ValueError('more than 12000 distinct hidden states')
        self.states=list(reps.values())
        self.class_of=[0]*n
        catalog={k:i for i,k in enumerate(reps)}
        for s in order:
            self.class_of[s]=catalog[tuple(v[s] for v in misses)]
        groups=defaultdict(int)
        paths=[[sum(index[x] for x in p) for p in g] for g in menu.paths]
        for j,s in enumerate(self.states):
            pattern=tuple(any(p&s==p for p in g) for g in paths)
            groups[pattern]|=1<<j
        self.labels=[dict(zip(menu.names,v)) for v in groups]
        self.groups=list(groups.values())
        actions={}
        self.probes=[]
        for k,v in enumerate(misses):
            found={}
            pairs=[(v[s],1<<j) for j,s in enumerate(self.states)]
            for s in self.states:
                h=v[s]
                if h and h not in found:
                    # Bit j is one for a NEGATIVE answer.
                    column=sum(b for t,b in pairs if t&h)
                    if column:
                        actions.setdefault(column,(k,s))
                        found[h]=column
                        if len(actions)>8000:
                            raise ValueError('more than 8000 distinct masked queries')
            self.probes.append([found.get(h) for h in v])
        self.columns=list(actions)
        self.column={c:j for j,c in enumerate(self.columns)}
        self.actions=list(actions.values())

    def expand(self,s):
        return [self.xs[j] for j in members(s)]

    def transport(self,perm):
        """Permute address positions. Every named output must be fixed."""
        if sorted(perm)!=list(range(len(self.xs))):
            raise ValueError('not an address permutation')
        change={x:self.xs[j] for x,j in zip(self.xs,perm)}
        for group in self.menu.paths+self.menu.layers:
            if {frozenset(change[x] for x in h) for h in group}!=set(group):
                raise ValueError('permutation changes an output or a layer')
        moved=[0]
        for i in perm:
            moved.extend([s|(1<<i) for s in moved])
        rows=[self.class_of[moved[s]] for s in self.states]
        cols=[self.column[self.probes[k][moved[s]]] for k,s in self.actions]
        return rows,cols,perm

    def compile(self,perms=(),**options):
        solver=minimax.Solver(self.columns,self.groups,**options)
        tree,cost,fail=solver.plan([self.transport(p) for p in perms])
        def emit(plan):
            if type(plan) is int:
                return self.labels[plan]
            question,no,yes=plan
            k,s=self.actions[question]
            return [k,self.expand(s),emit(no),emit(yes)]
        proof=minimax.export(fail,self.states)
        return dict(addresses=self.xs,states=len(self.states),questions=len(self.columns),
                    visited=solver.visits,worst=cost,tree=emit(tree),lower=proof)


def solve(groups,request):
    menu=observer.Menu(groups)
    if request is None:
        request={}
    if not isinstance(request,dict) or set(request)-{'at','summary'}:
        raise ValueError('expected at or summary in a decoding request')
    result=Table(menu).compile()
    if 'at' in request:
        active=pivotal.state(request['at'],menu.atoms)
        item=apply(menu.layers,result['tree'],active)
        direct=dict(zip(menu.names,menu.evaluate(menu.cuts,active)))
        if item['answers']!=direct or len(item['reads'])>result['worst']:
            raise ValueError('inconsistent decoder')
        result['at']=item
    if request.get('summary'):
        result['lower_nodes']=len(result.pop('lower'))
        del result['tree']
    return result
