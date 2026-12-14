"""Worst-case binary interrogation, with a reusable obstruction for every rejection.

A negative result at depth d-1 rules out every first question constant on
its support. A family of these failures with no common splitter is in turn
a negative result at depth d. Positive trees and negative proofs have separate
representations. The solver only sees the question table and target partition.
"""
from collections import defaultdict,deque
from functools import lru_cache

from inquire import members

count=getattr(int,'bit_count',lambda x:bin(x).count('1'))


def first(x):
    return (x&-x).bit_length()-1


class Failure:
    __slots__=('case','rows','test','value')
    def __init__(self,case,rows,test,value):
        self.case,self.rows,self.test,self.value=case,rows,test,value


def export(fail,states):
    """DAG in postorder. The bound of an internal node is 1+min(child bounds)."""
    if fail is None:
        return []
    out=[]
    ids={}
    shared={}
    def emit(f):
        if f not in ids:
            if f.case=='all':
                row=['all',*[emit(g) for g in f.value]]
            elif f.case=='rename':
                child,permutation=f.value
                row=['rename',emit(child),permutation]
            else:
                row=[f.case,*[states[i] for i in f.value]]
            key=tuple(row) if row[0]!='rename' else ('rename',row[1],tuple(row[2]))
            ids[f]=shared.setdefault(key,len(out))
            if ids[f]==len(out):
                out.append(row)
        return ids[f]
    emit(fail)
    return out


class Solver:
    def __init__(self,columns,groups,*,limit=250000):
        n=sum(map(count,groups))
        self.full=(1<<n)-1
        self.tests=(1<<len(columns))-1
        if not n or not all(groups) or any(g<0 for g in groups) or sum(groups)!=self.full:
            raise ValueError('expected a partition of the rows')
        self.cols=columns
        self.groups=groups
        self.rows=R=[0]*n
        for j,p in enumerate(columns):
            if not 0<=p<=self.full:
                raise ValueError('test outside the table')
            b=1<<j
            for i in members(p):
                R[i]|=b
        lab={}
        for t,g in enumerate(groups):
            for i in members(g):
                if R[i] in lab and lab[R[i]]!=t:
                    raise ValueError('different outputs on identical query rows')
                lab[R[i]]=t
        self.blocks=self.packing()
        self.limit=limit
        self.visits=0

    def packing(self):
        """At a row x, pack disjoint sets of tests separating x from rivals.
        Subsets remain valid lower bounds. Missing a packing only costs time.
        """
        R=self.rows
        packs=[]
        for g in self.groups:
            if 2*count(g)>len(R):
                continue
            rivals=list(members(self.full^g))
            for i in members(g):
                dif=[(count(R[i]^R[j]),R[i]^R[j],j) for j in rivals]
                small=[]
                for _,c,j in sorted(dif):
                    if all(c&d!=d for d,_ in small):
                        small.append((c,j))
                        if len(small)>=96:
                            break
                best=0
                start=len(packs)
                def grow(cand,w,k):
                    nonlocal best
                    if len(packs)-start>=64 or len(cand)+k<=max(1,best-1):
                        return
                    if not cand:
                        best=max(best,k)
                        packs.append((k,i,w))
                    for a,(c,j) in enumerate(cand):
                        grow([(d,r) for d,r in cand[a+1:] if not d&c],w|1<<j,k+1)
                grow(small,0,0)
        return sorted(packs,reverse=True)

    def split(self,s):
        """Bit set of questions taking both values on s."""
        R=self.rows
        k=first(s)
        diff=0
        for j in members(s^(1<<k)):
            diff|=R[k]^R[j]
            if diff==self.tests:
                break
        return diff

    def no(self,case,indices):
        s=sum(1<<j for j in indices)
        return Failure(case,s,self.split(s),indices)

    def combine(self,children):
        # Greedy cover. Every retained child kills another set of questions.
        # Their union can be used at any node.
        must=self.tests
        core=[]
        while must:
            best=min(children,key=lambda c:(count(must&c.test),count(c.rows)))
            if must==must&best.test:
                raise ValueError('incomplete lower bound')
            core.append(best)
            must&=best.test
        rows=split=0
        rep=self.rows[first(core[0].rows)]
        for c in core:
            rows|=c.rows
            split|=c.test|(rep^self.rows[first(c.rows)])
        return Failure('all',rows,split,core)

    def last(self,groups):
        """All possible one-bit tests must separate every opposite pair."""
        (l,a),(r,b)=groups
        x,y=first(a),first(b)
        R=self.rows
        cand=R[x]^R[y]
        core=[self.no('labels',[x,y])]
        for start,g,j in ((x,a,y),(y,b,x)):
            for k in members(g^(1<<start)):
                if cand&(R[k]^R[start]):
                    cand&=R[k]^R[j]
                    core.append(self.no('labels',[k,j]))
                    if not cand:
                        return self.combine(core)
        q=first(cand)
        return [q,l,r] if R[x]>>q&1 else [q,r,l]

    def plan(self,images=()):
        R=self.rows
        learned=defaultdict(lambda:deque(maxlen=164))
        index=defaultdict(list)
        for n,i,w in self.blocks:
            index[i].append((n,w))
        rows=sum(1<<i for i in index)
        def candidates(s,d):
            for i in members(s&rows):
                for n,w in index[i]:
                    if n<d:
                        break
                    yield i,w
        def failure(d,core):
            result=self.combine(core)
            learned[d].appendleft(result)
            return result
        def image(s,p):
            return sum(1<<p[i] for i in members(s))
        @lru_cache(32000)
        def visit(s,d,fix):
            self.visits+=1
            if self.visits>self.limit:
                raise ValueError('exceeded worker budget for exact depth')
            groups=[(i,g&s) for i,g in enumerate(self.groups) if g&s]
            if len(groups)==1:
                return groups[0][0]
            if len(groups)>1<<d:
                return self.no('labels',[first(g) for _,g in groups[:(1<<d)+1]])
            if d==1:
                return self.last(groups)
            lower=[]
            active=self.tests
            for g in learned[d]:
                if s&g.rows==g.rows:
                    return g
            for g in learned[d-1]:
                if active&g.test!=active and s&g.rows==g.rows:
                    lower.append(g)
                    active&=g.test
                    if not active:
                        return failure(d,lower)
            for i,w in candidates(s,d):
                h=s&w
                k=count(h)
                if k>d:
                    return self.no('pack',[i,*members(h)])
                if k==d:
                    # With d tests left even one wasted test is fatal.
                    keep=0
                    for j in members(h):
                        keep|=R[i]^R[j]
                    if active&keep!=active:
                        lower.append(Failure('pack',h|1<<i,keep,[i,*members(h)]))
                        active&=keep
                        if not active:
                            return failure(d,lower)
            choices=[]
            sizes0=[count(g) for _,g in groups]
            total=sum(sizes0)
            done=set()
            for j in members(active):
                p=self.cols[j]
                a=p&s
                b=s^a
                if not a or not b:
                    continue
                z=min(a,b)
                if z in done:
                    continue
                done.add(z)
                ca=cb=0
                mixed=0
                balance=0
                for (_,g),n in zip(groups,sizes0):
                    left=count(g&a)
                    ca+=left>0
                    cb+=left<n
                    if 2*n<=total:
                        mixed+=left*(n-left)/n
                        balance+=min(left,n-left)
                na=count(a)
                # Split rare outputs to avoid concentrating the hard rows.
                metric=(-balance,ca+cb) if d>=4 else (ca+cb,max(ca,cb),-mixed)
                choices.append((*metric,-na*(total-na),j,a,b,ca<cb or (ca==cb and 2*na<total)))
            for *_,j,a,b,flip in sorted(choices):
                if not active>>j&1:
                    continue
                if flip:
                    a,b=b,a
                sub=tuple(k for k in fix if images[k][1][j]==j) if d>=5 else ()
                left=visit(a,d-1,sub)
                if isinstance(left,Failure):
                    dead=left
                else:
                    right=visit(b,d-1,sub)
                    if not isinstance(right,Failure):
                        return [j,right,left] if flip else [j,left,right]
                    dead=right
                lower.append(dead)
                active&=dead.test
                # Images fix every preceding test, hence the whole cell s.
                for k in fix:
                    rows,cols,perm=images[k]
                    if active>>cols[j]&1:
                        h=Failure('rename',image(dead.rows,rows),image(dead.test,cols),(dead,perm))
                        lower.append(h)
                        active&=h.test
                if not active:
                    return failure(d,lower)
            # Constant questions are eliminated by every nonempty child.
            return failure(d,lower)

        worst=(len(self.groups)-1).bit_length()
        lower=None if not worst else self.no('labels',[first(g) for g in self.groups])
        if self.blocks and self.blocks[0][0]>worst:
            worst,x,w=self.blocks[0]
            lower=self.no('pack',[x,*members(w)])
        try:
            while True:
                result=visit(self.full,worst,tuple(range(len(images))))
                if not isinstance(result,Failure):
                    return result,worst,lower
                lower=result
                worst+=1
        finally:
            visit.cache_clear()
