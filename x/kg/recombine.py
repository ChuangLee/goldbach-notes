"""Check a proposed experiment under recombination of two row selections.

An instance declares the public candidates. The unknown selection is known
to include the common part of two examples unless a larger scope is given.
Only the row tag histogram, edge color histogram and degree histogram are
published. Vertex labels and per-vertex tag lists do not enter those reports.
All new questions are generated without target labels.
"""
from collections import Counter
from functools import lru_cache
from itertools import combinations, permutations
from math import comb
import ability
import repair


def canon(edges):
    n=1+max(max(e) for e in edges)
    return min(tuple(sorted(tuple(sorted((p[i],p[j]))) for i,j in edges))
               for p in permutations(range(n)))


@lru_cache(None)
def patterns(depth):
    """All connected simple graphs with 1..depth edges up to renaming."""
    if type(depth)!=int or not 0<=depth<=5:
        raise ValueError('choose depth from 0 to 5')
    shapes={((0,1),)}
    out=[]
    for count in range(1,depth+1):
        new=set()
        for graph in sorted(shapes,key=lambda x:(max(max(e) for e in x),x)):
            size=1+max(max(e) for e in graph)
            automorphisms=sum(all(tuple(sorted((p[i],p[j]))) in graph for i,j in graph)
                              for p in permutations(range(size)))
            out.append((graph,automorphisms))
            if count<depth:
                for e in combinations(range(size+1),2):
                    if e not in graph:
                        new.add(canon(graph+(e,)))
        shapes=new
    return tuple(out)


def count(graph,automorphisms,S,neighbors):
    """Embeddings up to automorphisms, non-induced. A vertex cannot be reused."""
    vertices=set(i for edge in graph for i in edge)
    adj={i:{v for e in graph if i in e for v in e if v!=i} for i in vertices}
    def visit(placed,remaining):
        if not remaining:
            return 1
        a=min(remaining,key=lambda v:(-len(adj[v]&placed.keys()),-len(adj[v]),v))
        available=S-set(placed.values())
        for u in adj[a]&placed.keys():
            available.intersection_update(neighbors[placed[u]])
        return sum(visit({**placed,a:j},remaining-{a}) for j in available)
    total=visit({},vertices)
    if total%automorphisms:
        raise ValueError('embedding count inconsistent')
    return total//automorphisms


def bijection(A,B,edge):
    """Search for a color-preserving relabeling, without tags or addresses."""
    def key(v,S):
        return tuple(sorted(edge[v][w] for w in S if w in edge[v]))
    choices={i:[j for j in B if key(i,A)==key(j,B)] for i in A}
    order=sorted(A,key=lambda i:(len(choices[i]),i))
    def visit(assign):
        if len(assign)==len(order):
            return assign
        i=order[len(assign)]
        for j in choices[i]:
            if j not in assign.values() and all(edge[i].get(u)==edge[j].get(v)
                                               for u,v in assign.items()):
                r=visit({**assign,i:j})
                if r is not None:
                    return r
    return visit({})


class Pool:
    def __init__(self,data):
        if (not isinstance(data,dict) or set(data)-{'tags','edges','seeds','anchors','depth','order'}
                or not {'tags','edges','seeds'}<=data.keys() or not isinstance(data['tags'],dict)):
            raise ValueError('expected tags, edges and seeds, optional anchors, depth, order')
        self.tags=data['tags']
        self.names=ability.names(list(self.tags))
        def loose(xs):
            return set(ability.names(xs)) if xs!=[] else set()
        self.tags={k:loose(v) for k,v in self.tags.items()}
        self.edges={i:{} for i in self.names}
        if not isinstance(data['edges'],list):
            raise ValueError('edge table must be an array')
        for r in data['edges']:
            if (not isinstance(r,list) or len(r)!=3 or
                    not all(isinstance(t,str) and t for t in r)):
                raise ValueError('expected named unordered colored edges')
            i,j,c=r
            if i==j or i not in self.tags or j not in self.tags or j in self.edges[i]:
                raise ValueError('invalid or repeated edge')
            self.edges[i][j]=self.edges[j][i]=c
        self.neighbors={i:set(self.edges[i]) for i in self.names}
        if not isinstance(data['seeds'],list) or len(data['seeds'])!=2:
            raise ValueError('expected two seed lists')
        self.seeds=[set(ability.names(t)) for t in data['seeds']]
        a,b=self.seeds
        if a==b or not a|b<=set(self.names) or len(a)!=len(b):
            raise ValueError('different equal-size seed sets required')
        if len(a)>16:
            raise ValueError('use a local table of at most sixteen vertices per seed')
        self.old=self.profile(a)
        if self.old!=self.profile(b):
            raise ValueError('seed observations already differ')
        self.depth=ability.natural(data.get('depth',3))
        self.order=ability.natural(data.get('order',2))
        anchors=data.get('anchors',{})
        if not isinstance(anchors,dict):
            raise ValueError('anchors must be named lists of tags')
        self.anchors={i:loose(anchors[i]) for i in ability.names(list(anchors))} if anchors else {}
        if set(self.anchors)&set(self.names):
            raise ValueError('new anchors must be outside the candidate list')

    def profile(self,S):
        tags=Counter(x for v in S for x in self.tags[v])
        pairs=Counter(self.edges[v][u] for u,v in combinations(sorted(S),2) if u in self.edges[v])
        degrees=sorted(len(S&self.neighbors[v]) for v in S)
        return dict(tags=dict(sorted(tags.items())),pairs=dict(sorted(pairs.items())),degrees=degrees)

    def complete(self):
        a,b=self.seeds
        fixed=a&b
        candidates=sorted(set(self.names)-fixed)
        k=len(a)-len(fixed)
        total=comb(len(candidates),k)
        if total>200000:
            raise ValueError('too many subsets, restrict the candidate pool')
        out=self.seeds[:]
        for choice in combinations(candidates,k):
            S=fixed|set(choice)
            if S!=a and S!=b and self.profile(S)==self.old:
                out.append(S)
        return out,total

    def design(self):
        worlds,tried=self.complete()
        tests=[]
        for shape,aut in patterns(self.depth):
            results=[count(shape,aut,s,self.neighbors) for s in worlds]
            tests.append([ability.token(shape),results,len(shape)])
        groups=[]
        maps=[]
        for i,S in enumerate(worlds):
            for j in groups:
                bij=bijection(worlds[j],S,self.edges)
                if bij is not None:
                    break
            else:
                groups.append(i)
                j=i
                bij={u:u for u in S}
            maps.append([j,dict(sorted(bij.items()))])
        anchors=[]
        old=[]
        for key,tags in sorted(self.anchors.items()):
            sizes={i:len(m&tags) for i,m in self.tags.items()}
            for order in range(1,min(max(sizes.values()),self.order)+1):
                answers=[sum(comb(sizes[i],order) for i in s) for s in worlds]
                if order==1:
                    if len(set(answers))!=1:
                        raise ValueError('first order is a linear combination of old tags')
                    old.append([key,answers[0]])
                else:
                    anchors.append([ability.token([key,order]),answers,order])
        return dict(worlds=[sorted(s) for s in worlds],tried=tried,report=self.old,
                    graphs=maps,internal=tests,first=old,external=anchors)


def generate(data):
    return Pool(data).design()


def evaluate(report,weights):
    if not isinstance(weights,dict) or any(type(x)!=int for x in weights.values()):
        raise ValueError('supply integer target weights by candidate row')
    if not all(set(s)<=weights.keys() for s in report['worlds']):
        raise ValueError('missing weight for a possible row')
    goal=[sum(weights[k] for k in S) for S in report['worlds']]
    n=len(goal)
    names=['S'+str(i) for i in range(n)]
    exact=[root for root,bij in report['graphs']]
    conflict=next(([j,i] for i,j in enumerate(exact) if goal[i]!=goal[j]),None)
    def trial(size,tests,additional=False):
        machine=dict(worlds=names[:size],budget=0,actions=[])
        if additional:
            machine['given']=exact[:size]
        return repair.search(machine,goal[:size],[[k,v[:size],t] for k,v,t in tests])
    return dict(task=goal,seed=trial(2,report['internal']),
                all_inputs=trial(n,report['internal']),same_graph=conflict,
                full_graph=trial(n,[],True),outside=trial(n,report['external'],True),
                alone=trial(n,report['external']))
