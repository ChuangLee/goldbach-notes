"""Test interfaces to a monotone proof system, with reusable copies.

Each world enables a nonempty subset of the root's minimal supports.
First reveal exactly which branches have an enabled support. One replay
withdraws a chosen set of premises and reports if any support survives.
Count the shortest adaptive identification under a singleton promise,
then generate an optimal check of this very promise at each leaf.
"""
from collections import defaultdict
from functools import lru_cache
from itertools import combinations
import panel


def ordered(g):
    return (len(g),sorted(g))


def menu(groups):
    if not isinstance(groups,dict) or not groups:
        raise ValueError('expected a nonempty map of branch to supports')
    table=defaultdict(set)
    for name,row in sorted(groups.items()):
        if not isinstance(name,str) or not name or not isinstance(row,list):
            raise ValueError('invalid branch or supports')
        for s in row:
            if not isinstance(s,list) or any(not isinstance(v,str) or not v for v in s):
                raise ValueError('invalid premise names')
            table[frozenset(s)].add(name)
    if not table or any(s<t for s in table for t in table):
        raise ValueError('expected a nonempty antichain of global minimal supports')
    supports=sorted(table,key=ordered)
    return supports,[table[s] for s in supports]


def masks(group,supports,pooled):
    # Replies are encoded as sets of indices at which the root would die.
    letters={}
    for x in sorted(set().union(*(supports[i] for i in group))):
        key=sum(1<<j for j,i in enumerate(group) if x in supports[i])
        letters.setdefault(key,(x,))
    out={0:()}
    for m,append in letters.items():
        for r,old in list(out.items()) if pooled else [(0,())]:
            row=old+append
            if m|r not in out or len(row)<len(out[m|r]):
                out[m|r]=row
    del out[0]
    return out


def strategy(group,supports,pooled):
    words=masks(group,supports,pooled)
    @lru_cache(None)
    def solve(S):
        if S.bit_count()==1:
            return 0,group[S.bit_length()-1]
        distinct={}
        for key,word in words.items():
            a,b=S&key,S&~key
            if a and b:
                split=min(a,b)
                if split not in distinct or len(word)<len(distinct[split][0]):
                    distinct[split]=word,a,b
        best=None
        lower=(S.bit_count()-1).bit_length()
        for word,a,b in sorted(distinct.values(),key=lambda t:(
                max(t[1].bit_count(),t[2].bit_count()),len(t[0]),t[0])):
            dead,live=solve(a),solve(b)
            depth=1+max(dead[0],live[0])
            if best is None or depth<best[0]:
                best=(depth,[list(word),dead[1],live[1]])
            if depth==lower:
                break
        if best is None:
            raise ValueError('distinct supports not separable')
        return best
    return solve((1<<len(group))-1)


def joins(group,supports):
    """A clique whose two-member joins are genuine premise worlds.

    With one question left a strategy cannot tell both singletons from
    their OR. Adjacent singleton transcripts must diverge earlier.
    """
    edges=set()
    for a,b in combinations(group,2):
        union=supports[a]|supports[b]
        if not any(t<=union for j,t in enumerate(supports) if j not in (a,b)):
            edges.add((a,b))
    for k in range(len(group),1,-1):
        for g in combinations(group,k):
            if all(pair in edges for pair in combinations(g,2)):
                return list(g),1+(k-1).bit_length()
    return group[:1],0


def play(plan,answers):
    """Reply-only interface. A true answer means that root still holds."""
    if (not isinstance(answers,list) or not answers or not isinstance(answers[0],list)
            or any(type(x)!=bool for x in answers[1:])):
        raise ValueError('expected a branch list followed by Boolean survival answers')
    seen=sorted(set(answers[0]))
    names=set().union(*(r['branches'] for r in plan['groups']))
    if not set(seen)<=names:
        raise ValueError('unknown branch')
    row=next((r for r in plan['groups'] if r['branches']==seen),None)
    if not row:
        if not seen or set().union(*(set(r['branches']) for r in plan['groups']
                                    if set(r['branches'])<=set(seen)))!=set(seen):
            raise ValueError('impossible branch list')
        if len(answers)>1:
            raise ValueError('extra answers')
        return dict(multiple=True)
    if 'tree' not in row:
        return dict(pending=row['members'])
    tree=row['tree']
    j=1
    while isinstance(tree,list):
        if j==len(answers):
            return dict(withdraw=tree[0])
        tree=tree[1+int(answers[j])]
        j+=1
    for x in plan['check'][str(tree)]:
        if j==len(answers):
            return dict(withdraw=[x],candidate=tree)
        if answers[j]:
            if len(answers)>j+1:
                raise ValueError('extra answers')
            return dict(multiple=True)
        j+=1
    if len(answers)!=j:
        raise ValueError('extra answers')
    return dict(unique=tree,support=plan['supports'][tree])


def solve(groups):
    supports,branch=menu(groups)
    parts=defaultdict(list)
    for i,row in enumerate(branch):
        parts[tuple(sorted(row))].append(i)
    all_atoms=set().union(*supports)
    report=dict(supports=[sorted(t) for t in supports],groups=[],check={})
    lengths=[]
    def verify(i,dead):
        # Extra paths may coexist. One new negative answer for x in S
        # rules out precisely the still possible rivals not containing x.
        rivals=[j for j,t in enumerate(supports)
                if i!=j and branch[j]<=branch[i] and all(t&drop for drop in dead)]
        atoms=sorted(supports[i])
        rows=[sum(1<<k for k,j in enumerate(rivals) if x not in supports[j]) for x in atoms]
        tests,_=panel.cover(rows,atoms,len(rivals))
        report['check'][str(i)]=tests
    for row,g in sorted(parts.items(),key=lambda pair:(-len(pair[1]),pair[0])):
        slot=dict(branches=list(row),members=g)
        report['groups'].append(slot)
        if len(g)>12:
            slot['pending']='split this group before an exact adaptive search'
            continue
        a,_=strategy(g,supports,False)
        b,plan=strategy(g,supports,True)
        clique,bound=joins(g,supports)
        slot.update(single=a,pooled=b,tree=plan,clique=clique,joint_lower=bound)
        for i in g:
            dead=[]
            tree=plan
            steps=0
            while isinstance(tree,list):
                drop=set(tree[0])
                gone=bool(supports[i]&drop)
                if gone:
                    dead.append(drop)
                tree=tree[1 if gone else 2]
                steps+=1
            assert i==tree
            verify(i,dead)
            lengths.append(steps+len(report['check'][str(i)]))
    complete=[r for r in report['groups'] if 'tree' in r]
    report['summary']=dict(branches=len(groups),active=len(set().union(*branch)),
            premises=len(all_atoms),paths=len(supports),initial=len(parts),
            ambiguous=sum(len(g)>1 for g in parts.values()),
            ties=sum(len(g)*(len(g)-1)//2 for g in parts.values()),
            pending=len(parts)-len(complete),
            one=max((r['single'] for r in complete),default=None),
            pooled=max((r['pooled'] for r in complete),default=None),
            joint_lower=max((r['joint_lower'] for r in complete),default=None),
            with_check=max(lengths,default=None),
            need_check=sum(bool(r) for r in report['check'].values()))
    return report


def audit(plan):
    """Break the promise by actually taking unions of two premise sets."""
    paths=list(map(frozenset,plan['supports']))
    branch={i:set(r['branches']) for r in plan['groups'] for i in r['members']}
    count=collision=pending=0
    first=None
    for size in (1,2):
        for choice in combinations(range(len(paths)),size):
            w=frozenset().union(*(paths[i] for i in choice))
            live=[i for i,t in enumerate(paths) if t<=w]
            keys=sorted(set().union(*(branch[i] for i in live)))
            trace=[keys]
            while True:
                state=play(plan,trace)
                if 'withdraw' not in state:
                    break
                trace.append(any(not paths[i].intersection(state['withdraw']) for i in live))
            if 'pending' in state:
                pending+=1
                continue
            count+=1
            if len(live)==1:
                if state.get('unique')!=live[0]:
                    raise ValueError('lost a valid support')
                continue
            if not state.get('multiple'):
                raise ValueError('failed joint counterexample')
            if any(keys==r['branches'] for r in plan['groups']):
                collision+=1
                if first is None:
                    first=dict(input=sorted(w),enabled=live,replies=trace)
    return dict(tested=count,unresolved=pending,undetected_without_checks=collision,first=first)
