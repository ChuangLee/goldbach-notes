"""Synthesize branch membership filters for repeatable proof withdrawals.

Upper bound: isolate every path by a single Boolean response.
Lower bound: on the all-live path select one indispensable comparison
per membership type. Branches are read for free before the experiments.
The two bounds may differ. Ties give a proven optimum even with adaptivity.
"""
from collections import defaultdict
from functools import lru_cache
from itertools import combinations
import ability
import intervene
import panel
import withdraw


def forced_calls(S,B,free,private):
    """Constant-positive queries plus a residual information bound.

    Leave all but a few independently removable supports on. A query
    isolating any fixed support is constant throughout this family.
    """
    rows=set(range(len(S)))
    total=set().union(*B)
    missing=rows-set(free)-private
    # Search small residual cubes of the all-live family. Every reported
    # bound is valid even when there is no short witness of optimality.
    best=dict(lower=len(private),optional=[],patterns=[[]],required=sorted(private))
    if not missing or len(missing)>10:
        return best
    owners={k:{i for i,b in enumerate(B) if k in b} for k in total}
    for c in range(min(len(private),2)+1):
        for reserve in combinations(sorted(private),c):
            fixed=private-set(reserve)
            optional=sorted(missing|set(reserve))
            possible=[]
            for mask in range(1<<len(optional)):
                absent={optional[i] for i in panel.bits(mask)}
                if any(not (z-absent) or (len(z-absent)==1 and (z-absent)<=fixed)
                       for z in owners.values()):
                    continue
                on=set().union(*(S[i] for i in rows-absent))
                if not any(S[i]<=on for i in absent):
                    possible.append(sorted(absent))
            if not possible:
                continue
            bound=len(fixed)+(len(possible)-1).bit_length()
            if bound>best['lower']:
                best=dict(lower=bound,optional=optional,patterns=possible,required=sorted(fixed))
                if bound==len(rows)-len(free):
                    return best
    return best


def partition(items,feasible):
    """Fewest disjoint blocks. Removing a type only makes a block easier."""
    if not items:
        return []
    entries=sorted(items)
    index=defaultdict(list)
    def grow(mask,block,i):
        for j in range(i,len(entries)):
            b=block+(entries[j],)
            if feasible(b):
                code=mask|(1<<j)
                for t in panel.bits(code):
                    index[t].append(code)
                grow(code,b,j+1)
    grow(0,(),0)
    order=sorted(range(len(entries)),key=lambda i:len(index[i]))
    if not index[order[0]]:
        return None
    biggest=max(t.bit_count() for v in index.values() for t in v)
    for v in index.values():
        v.sort(key=lambda w:-w.bit_count())
    @lru_cache(None)
    def best(left):
        if not left:
            return ()
        u=next(i for i in order if left&(1<<i))
        chosen=None
        seen=set()
        for pack in index[u]:
            part=pack&left
            if part in seen:
                continue
            seen.add(part)
            rem=left^part
            if chosen and (len(chosen)-2)*biggest<rem.bit_count():
                continue
            nxt=(part,)+best(rem)
            if chosen is None or len(nxt)<len(chosen):
                chosen=nxt
                if len(chosen)==(left.bit_count()+biggest-1)//biggest:
                    break
        return chosen
    return [[entries[i] for i in panel.bits(m)] for m in best((1<<len(entries))-1)]


def solve(groups,width):
    k=ability.natural(width)
    S,B=withdraw.menu(groups)
    if any(not e for e in S):
        raise ValueError('nonempty supports required')
    U=frozenset(range(len(S)))
    pats=sorted(set(tuple(sorted(b)) for b in B))
    clusters=intervene.components(S)
    owners=[pats.index(tuple(sorted(b))) for b in B]
    idx=[frozenset(i for i in U if owners[i]==t) for t in range(len(pats))]
    free={}
    for i in U:
        unique=B[i]-set().union(*(B[j] for j in U-{i}))
        if unique:
            free[i]=min(unique)
    private={i for i in U-set(free) if S[i]-set().union(*(S[j] for j in U-{i}))}

    @lru_cache(None)
    def block(active,save):
        banned=S[save] if save is not None else frozenset()
        return intervene.covering([S[i]-banned for i in sorted(active) if i!=save])

    def ask(active,save):
        return sorted(a for C in clusters for a in block(C&active,save if save in C else None))

    root={i:ask(U,i) for i in U-set(free)}
    require={i for i,t in root.items() if len(t)>k}
    upper={t:rows&require for t,rows in enumerate(idx) if rows&require}
    lower={t:rows&private for t,rows in upper.items() if rows&private}
    # Even if several filters accept a type, its chosen private witness
    # uses just one. Assign that type to this filter in the lower bound.
    lower={t:{max(sorted(w),key=lambda i:len(ask(idx[t],i)))} for t,w in lower.items()}

    def pack(needs):
        @lru_cache(None)
        def cost(sub):
            h=len(block(sub,None))
            penalty=max((len(block(sub,i))-h for i in sub if i in wanted),default=-1)
            return h,penalty
        wanted=set().union(*needs.values())
        def fits(patterns):
            active=frozenset().union(*(idx[t] for t in patterns))
            count,extra=0,-1
            for C in clusters:
                sub=C&active
                if not sub:
                    continue
                h,r=cost(sub)
                count+=h
                extra=max(extra,r)
                if count+extra>k:
                    return False
            return True
        return partition(needs,fits)

    small,big=pack(lower),pack(upper)
    calls=forced_calls(S,B,free,private)
    plan=dict(supports=[sorted(t) for t in S],branches=[sorted(v) for v in B],
              signatures=[list(g) for g in pats],witnesses=sorted(i for v in lower.values() for i in v),
              necessary=small,panels=big,calls=calls,initial=[[i,k] for i,k in sorted(free.items())])
    plan['summary']=dict(width=k,filters_lower=None if small is None else len(small),
                         filters_upper=None if big is None else len(big),
                         calls_lower=calls['lower'],calls_upper=None if big is None else len(root),
                         impossible=small is None)
    if big is not None:
        mapping={t:j for j,part in enumerate(big) for t in part}
        sets=[frozenset().union(*(idx[t] for t in part)) for part in big]
        plan['filters']=[sorted(m) for m in sets]
        tests=[]
        for i in sorted(root):
            f=mapping[owners[i]] if i in require else None
            family=U if f is None else sets[f]
            q=ask(family,i)
            if len(q)>k or [j for j in sorted(family) if S[j].isdisjoint(q)]!=[i]:
                raise ArithmeticError('did not isolate a single support')
            tests.append([i,f,q])
        plan['isolated']=tests
    return plan


def decode(result,seen):
    """[initial branch names, ordered Boolean responses] -> complete live family."""
    if 'isolated' not in result:
        raise ValueError('no direct protocol at this width')
    if (not isinstance(seen,list) or len(seen)!=2 or not isinstance(seen[0],list)
            or not all(isinstance(x,str) for x in seen[0]) or not isinstance(seen[1],list)
            or len(seen[1])!=len(result['isolated']) or not all(type(b)==bool for b in seen[1])):
        raise ValueError('expected initial branch names and Boolean replies')
    initial=set(seen[0])
    active=sorted([i for i,k in result['initial'] if k in initial]
                  +[r[0] for r,v in zip(result['isolated'],seen[1]) if v])
    atoms=set().union(*(result['supports'][i] for i in active))
    if (set().union(*(result['branches'][i] for i in active))!=initial
            or [i for i,s in enumerate(result['supports']) if set(s)<=atoms]!=active):
        raise ValueError('answers do not form a closed live family')
    return active
