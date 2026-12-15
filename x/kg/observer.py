"""Compile a menu of monotone predicates to minimum lossless future probes.

A probe is a monotone Boolean function on the same alphabet. Any probe may
be asked on a fresh copy of the unknown input with a specified extension.
Both menus must induce exactly the same equivalence on all future answers.
"""
from collections import defaultdict
from functools import cached_property
from itertools import combinations
from math import prod

import inquire

import delta
import logic
import pivotal


def branches(data):
    """Contributions to the surviving minimal root paths by direct child."""
    ctx=logic.Context(*data)
    goal='rev:R0'
    root=pivotal.checked_context(ctx,goal)
    active=set(map(frozenset,root))
    # The cut is on the original proof, before removing available premises.
    # A discarded proof in a child may become strictly shorter on projection.
    # Minimizing that child first would erase a surviving route to the root.
    retained={t for t in ctx.labels[goal] if ctx.feasible(t) and (t-ctx.env) in active}
    groups={}
    for k,v in sorted(data[1].items()):
        if 'R0' in v['parents']:
            sources={t-ctx.env for t in ctx.labels['rev:'+k] if t in retained}
            groups['rev:'+k]=[row for row in root if frozenset(row) in sources]
    if {frozenset(p) for g in groups.values() for p in g}!=active:
        raise ValueError('child paths do not cover the live root')
    return groups


def key(s):
    return len(s),sorted(s)


def union(rows):
    return frozenset().union(*rows)


class Menu:
    def __init__(self,groups):
        ordered=isinstance(groups,list)
        if isinstance(groups,list):
            groups={str(i):g for i,g in enumerate(groups)}
        if not isinstance(groups,dict) or not all(isinstance(k,str) for k in groups):
            raise ValueError('named or ordered list of finite support families')
        self.names=list(groups) if ordered else sorted(groups)
        self.paths=pivotal.families(groups[k] for k in self.names)
        self.cuts=[delta.blocker(g,limit=50000) for g in self.paths]
        self.atoms=union(p for g in self.paths for p in g)
        self.all=sorted({c for group in self.cuts for c in group if c},key=key)
        if len(self.all)>10000:
            raise ValueError('use a factored menu for large cut families')
        self.height={}
        self.build={frozenset():[]}
        self.chain=[]
        longest={}
        for c in self.all:
            sub=[h for h in self.height if h<c]
            if union(sub)==c:
                need=c
                recipe=[]
                for h in reversed(sub):
                    if need&h:
                        need=need-h
                        recipe.append(h)
                self.build[c]=recipe
            else:
                prev=max((longest[h] for h in sub),key=len,default=[])
                longest[c]=prev+[c]
                self.height[c]=len(prev)+1
                self.build[c]=[c]
                if len(longest[c])>len(self.chain):
                    self.chain=longest[c]
        self.layers=[[h for h,v in self.height.items() if v==i+1] for i in range(len(self.chain))]

    def prices(self,a):
        if not a<=self.atoms:
            raise ValueError('outside the question alphabet')
        d={x:len(self.atoms)+1 for x in self.atoms-a}
        for h in self.height:
            cost=len(h&a)
            for x in h-a:
                d[x]=min(d[x],cost)
        return d

    def close(self,a,t=0):
        if type(t) is not int or t<0:
            raise ValueError('expected nonnegative budget')
        a=pivotal.state(a,self.atoms)
        return a|frozenset(x for x,p in self.prices(a).items() if p>t)

    def compile(self,source,target):
        """Programs are ANDs of ORs of probes [source row, kept coordinates].
        Group as many singleton clauses as a single masked probe can read.
        The decoder adds every coordinate outside the mask before reading.
        """
        owner={}
        for i,group in enumerate(source):
            for c in group:
                owner.setdefault(c,i)
        def program(group):
            together=defaultdict(list)
            expr=[]
            for h in group:
                terms=self.build[h]
                if len(terms)==1:
                    together[owner[h]].append(h)
                else:
                    expr.append([[owner[g],sorted(g)] for g in terms])
            for i,cs in together.items():
                u=union(cs)
                if {g for g in source[i] if g<=u}==set(cs):
                    expr.append([[i,sorted(u)]])
                else:
                    expr.extend([[i,sorted(h)]] for h in cs)
            return expr
        return [program(group) for group in target]

    @cached_property
    def decode(self):
        return self.compile(self.layers,self.cuts)

    @cached_property
    def encode(self):
        return self.compile(self.cuts,self.layers)

    @staticmethod
    def evaluate(groups,a):
        return [all(a&h for h in group) for group in groups]

    @staticmethod
    def execute(program,groups,a):
        # Full fixed plan, no early exits. Reads with the same arguments are shared.
        values={}
        def read(k,mask):
            addr=(k,tuple(mask))
            if addr not in values:
                allowed=frozenset(mask)
                values[addr]=all(a&h for h in groups[k] if h<=allowed)
            return values[addr]
        for row in program:
            for clause in row:
                for i,v in clause:
                    read(i,v)
        result=[all(any(read(i,v) for i,v in clause) for clause in row) for row in program]
        return result,len(values)

    def header(self):
        return dict(targets=len(self.paths),nonconstant=sum(bool(g and g[0]) for g in self.paths),
                    atoms=len(self.atoms),cuts=len(self.all),irreducible=len(self.height),
                    minimum=len(self.chain),lengths=list(map(len,self.layers)),
                    decode_reads=self.execute(self.decode,self.layers,set())[1],
                    encode_reads=self.execute(self.encode,self.cuts,set())[1])

    def program(self):
        return dict(summary=self.header(),order=self.names,universe=sorted(self.atoms),
                    chain=[sorted(h) for h in self.chain],
                    layers=[[sorted(h) for h in layer] for layer in self.layers],
                    decode=self.decode,encode=self.encode)


def direct(menu):
    # Which immediate response vectors have a witness? Positive answers each
    # contribute one path. Anything else may be removed by monotonicity.
    atoms=[union(g) for g in menu.paths]
    results=[]
    for part in pivotal.components([a for a in atoms if a]):
        rows=[i for i,a in enumerate(atoms) if a and a<=part]
        if len(rows)>9:
            raise ValueError('immediate product exceeds the 512-state inquiry compiler')
        examples=[]
        for n in range(len(rows)+1):
            for yes in combinations(rows,n):
                no=[p for i in rows if i not in yes for p in menu.paths[i]]
                def prove(i,a):
                    if any(p<=a for p in no):
                        return
                    if i==n:
                        return a
                    for p in menu.paths[yes[i]]:
                        w=prove(i+1,a|p)
                        if w is not None:
                            return w
                a=prove(0,frozenset())
                if a is not None:
                    assert [i for i in rows if any(p<=a for p in menu.paths[i])]==list(yes)
                    examples.append([list(yes),sorted(a)])
        vectors=[[i in yes for i in rows] for yes,_ in examples]
        strategy=inquire.Questions(vectors).compile(vectors)
        results.append(dict(rows=rows,n=len(examples),examples=examples,plan=strategy['tree'],
                            worst=strategy['worst'],loss=strategy['loss']))
    n=prod(r['n'] for r in results)
    return dict(patterns=n,bits=(n-1).bit_length(),worst=sum(r['worst'] for r in results),factors=results)


def read_now(menu,plan,a):
    if not a<=menu.atoms:
        raise ValueError('unknown coordinate')
    result={k:(g==[frozenset()]) for k,g in zip(menu.names,menu.paths)}
    trace=[]
    for step in plan['factors']:
        rows=step['rows']
        def read(j):
            return any(p<=a for p in menu.paths[rows[j]])
        values,used=inquire.run(step['plan'],read)
        trace.extend([menu.names[rows[j]],v] for j,v,_ in used)
        for i,v in zip(rows,values):
            result[menu.names[i]]=v
    return dict(answers=result,reads=trace,worst=plan['worst'],bits=plan['bits'])


def solve(groups,action):
    menu=Menu(groups)
    if action=='summary':
        return menu.header()
    if action is None:
        return menu.program()
    if not isinstance(action,dict):
        raise ValueError('expected summary, null, or a state request')
    if 'now' in action:
        return read_now(menu,direct(menu),pivotal.state(action['now'],menu.atoms))
    if 'at' in action:
        a=pivotal.state(action['at'],menu.atoms)
        t=action.get('t',0)
        closed=menu.close(a,t)
        result,n=menu.execute(menu.decode,menu.layers,a)
        values,k=menu.execute(menu.encode,menu.cuts,a)
        if result!=menu.evaluate(menu.cuts,closed) or values!=menu.evaluate(menu.layers,closed):
            raise ValueError('failed a probe round trip')
        return dict(t=t,maximum=sorted(closed),answers=dict(zip(menu.names,result)),
                    probes=values,decode_reads=n,encode_reads=k)
    raise ValueError('expected an address set in at')
