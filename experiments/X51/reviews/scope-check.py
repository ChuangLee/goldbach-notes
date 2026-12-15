from pathlib import Path
from hashlib import sha256
from functools import lru_cache
from math import ceil
import sys,json
HERE=Path('experiments/X51')
sys.path.insert(0,'x/kg')
import visibility
D=json.loads((HERE/'visible-input.json').read_text())
ctx,O,local=visibility.proposals(D)
O=list(map(frozenset,O))
V=set.union(*map(set,O))
K=set.union(*(set(T) for T in O if len(T)==1))
U=V-K

def components(O,U):
    remaining=set(U)
    while remaining:
        x={min(remaining)}
        while any(s&x and s-x for s in O): x|=set.union(*(set(s) for s in O if s&x))
        remaining-=x
        yield tuple(sorted(x)),[i for i,s in enumerate(O) if s&x]

def cost(atoms,ids):
    n=len(atoms)
    edges=[sum(1<<atoms.index(a) for a in O[i]) for i in ids]
    masks={}
    for D in range(1,1<<n):
        A=0
        for s in edges:
            w=s&~D
            if w and not (w&(w-1)):
                A|=w
        if A and (A not in masks or masks[A].bit_count()>D.bit_count()):
            masks[A]=D
    # Keep cheapest representatives, then discard dominated ones.
    use=[]
    for A,d in sorted(masks.items(),key=lambda u:(u[1].bit_count(),-u[0].bit_count(),u)):
        if not any(A&b==A for b,c in use):
            use.append((A,d))
    cols={1<<i:[(A,d) for A,d in use if A>>i&1] for i in range(n)}
    @lru_cache(None)
    def f(S):
        if not S:return 0,0,()
        i=min((w for w in cols if w&S), key=lambda w:len(cols[w]))
        def choice(A,d):
            c,k,ds=f(S&~A)
            return c+d.bit_count(),k+1,ds+(d,)
        return min(choice(A,d) for A,d in cols[i])
    val,rounds,ds=f((1<<n)-1)
    import random
    g=random.Random(147)
    best=[0]*n
    incidence=[[i for i,(A,d) in enumerate(use) if A>>j&1] for j in range(n)]
    order=list(range(n))
    for z in range(2000):
        slack=[d.bit_count() for A,d in use]
        dual=[0]*n
        for x in order:
            dual[x]=min(slack[i] for i in incidence[x])
            for i in incidence[x]:
                slack[i]-=dual[x]
        if sum(dual)>sum(best):best=dual
        if sum(best)==val:break
        g.shuffle(order)
    assert val==sum(best)
    for d in range(1<<n):
        forced={a for j,a in enumerate(atoms) if d>>j&1}
        seen=set().union(*(O[i]-forced for i in ids if len(O[i]-forced)==1))
        assert sum(best[j] for j,a in enumerate(atoms) if a in seen)<=len(forced)
    return dict(dual=best,atoms=atoms,edges=ids,before=len(masks),pareto=len(use),states=f.cache_info().currsize,cost=val,rounds=rounds,probes=[[a for i,a in enumerate(atoms) if d>>i&1] for d in ds])

items=[cost(*c) for c in components(O,U)]


def balance(items,k=6,base=(0,)*6):
    out=[[] for _ in range(k)]
    for el in sorted(items,key=lambda el:(max(map(len,el['probes'])),el['cost']),reverse=True):
        for p,i in zip(sorted(el['probes'],key=len,reverse=True),sorted(range(k),key=lambda i:base[i]+len(out[i]))):
            out[i]+=p
    return list(map(sorted,out))


def expose(edges,schedule):
    source={}
    for t,d in enumerate([[],*schedule]):
        for i,S in enumerate(edges):
            left=set(S)-set(d)
            if len(left)==1:
                source.setdefault(left.pop(),[t,i])
    return source

def report(schedule,new=()):
    target=Y if new else V
    w=expose(O+list(new),schedule)
    assert set(w)==target
    assert all(len(set(d))==len(d) and set(d)<=target for d in schedule)
    assert len(schedule)==6
    load=list(map(len,schedule))
    return dict(forced=schedule,installed=new,load=load,total=sum(load),peak=max(load),
                uncovered_old=sorted(V-set(expose(O,schedule))),witness=w)

def fresh(m):
    assert 30<=m<=35
    T=sorted(Y-V)
    new=[]
    d=[set() for _ in range(6)]
    for b in range(m):
        small=b<6*m-176
        group=T[:6-small]
        T=T[6-small:]
        new.append(group)
        for t,x in zip((t for t in range(6) if not small or t!=b%6),group):
            d[t].update(set(group)-{x})
    assert not T
    old=balance(items,base=list(map(len,d)))
    return [sorted(a|set(b)) for a,b in zip(d,old)],new

def mixed(howmany):
    d,g=fresh(30)
    for t in range(howmany):
        x,=O[78]-set(d[t])
        d[t]=sorted((set(d[t])-O[78])|set(g[t]))
        g[t]=sorted(g[t]+[x])
    return d,g

tree=visibility.scan(D)
Y=set().union(*(set(t) for paths in local.values() for t in paths))
singles={p[0][0]:name for name,p in local.items() if len(p)==1 and len(p[0])==1}
assert set(singles)==Y and V<=Y and ctx.feasible(Y)
assert (len(Y),len(V),len(K),len(U))==(310,134,25,109)
assert O[78].isdisjoint(set().union(*O[:78])) and len(O[78])==6
assert all(not S<T for S in O for T in O)
assert tree['summary']==json.loads((HERE/'visible.json').read_text())['after']
assert tree['summary']['tree']['minimum']==len(Y-K)
for plan in (tree['tree'],tree['direct']):
    for row in plan['table']:
        t=set(row['term'])
        assert t==set().union(*(set(plan[key][j]) for key in ('old','extra') for j in row[key]))
    for key,r in plan['tasks'].items():
        terms=[set(plan['table'][i]['term']) for i in r['terms']]
        for t in terms:
            assert not any(u<t for u in terms)
            for x in t:
                b=t-{x}
                assert not any(u<=b for u in terms)
                assert all((s<=t)==(s<=b) for s in O)==(not any(x in s and s<=t for s in O))
        now=all(all(any(x in s and s<=t for s in O) for x in t) for t in terms)
        assert r['kind']==('now' if now else 'extension' if all(t<=V for t in terms) else 'absent')

assert all(n*(n+o-1)>=10*n-30+5*o for n in range(7) for o in range(7-n))
assert max(max(q['dual']) for q in items)==5
assert {x for q in items for x,y in zip(q['atoms'],q['dual']) if y==5}==O[78]|{'o:MGCr','o:TWd'}
old=report(balance(items))
assert (old['total'],old['peak'])==(sum(q['cost'] for q in items),31)==(181,31)
curve=[]
for m in range(30,36):
    q=report(*fresh(m))
    assert q['total']==1941-30*m and q['peak']==ceil(q['total']/6)
    curve.append(dict(m=m,load=q['load'],total=q['total'],peak=q['peak']))
pure=report(*fresh(30))
one=report(*mixed(1))
assert (one['total'],one['peak'])==(1041,174) and len(one['uncovered_old'])==1
bad,g=mixed(4)
lost=sorted(Y-set(expose(O+g,bad)))
assert len(lost)==12
tight_partners={}
for c in items:
    if 5 not in c['dual']:continue
    a=c['atoms']
    price=dict(zip(a,c['dual']))
    for x in a:
        if price[x]!=5:continue
        partners=set()
        for m in range(1<<len(a)):
            d={v for i,v in enumerate(a) if m>>i&1}
            if x not in d:continue
            seen={v for i in c['edges'] if len(O[i]-d)==1 for v in O[i]-d}
            if sum(price[v] for v in seen)==len(d):
                y,=(v for v in seen if price[v])
                assert price[y]==5
                partners.add(y)
        assert partners=={v for v in a if v!=x and price[v]==5}
        tight_partners[x]=sorted(partners)
# If no weight-5 atom is exposed in either heavy component, forcing
# any such atom costs at least one in local dual slack (RC3 may share it).
for c in items:
    if 5 not in c['dual']:continue
    a=c['atoms']
    price=dict(zip(a,c['dual']))
    heavy={v for v in a if price[v]==5}
    for m in range(1<<len(a)):
        d={v for i,v in enumerate(a) if m>>i&1}
        seen={v for i in c['edges'] if len(O[i]-d)==1 for v in O[i]-d}
        if not heavy&seen:
            assert len(d)-sum(price[v] for v in seen)>=(len(heavy&d) if 78 in c['edges'] else int(bool(heavy&d)))

def crossover36(skips):
    T=sorted(Y-V)
    d=[set() for _ in range(6)]
    g=[]
    for b in range(36):
        n=4 if b<4 else 5
        group,T=T[:n],T[n:]
        g.append(group)
        skip=({0,1} if b<2 else set(skips[b-2]) if b<4 else {(b-4)%6})
        for t,x in zip((t for t in range(6) if t not in skip),group):
            d[t].update(set(group)-{x})
    old=balance(items,base=list(map(len,d)))
    for t in (0,1):
        x,=O[78]-set(old[t])
        d[t].update(g[t])
        g[t]=sorted(g[t]+[x])
        old[t]=sorted(set(old[t])-O[78])
    return report([sorted(a|set(b)) for a,b in zip(d,old)],g)

crossover=crossover36(((0,1),(0,1)))
assert (crossover['total'],crossover['peak'])==(867,145)
output=dict(crossover36=crossover,tight_partners=tight_partners,snapshot=sha256((HERE/'visible-input.json').read_bytes()).hexdigest(),
            summary=tree['summary'],singletons=singles,components=items,
            checked_masks=sum(2**len(e['atoms']) for e in items),
            conventions='Round 0 free. Edge indices zero-based, old then installed. Witness [round,edge].',
            old=old,curve=curve,pure=pure,mixed=one,invalid_four_mixed_lost=lost)
raw=json.dumps(output,sort_keys=True,separators=(',',':'))+'\n'
path=HERE/'reviews'/'scope-check.json'
if '--check' in sys.argv:
    assert path.read_text()==raw
else:
    path.write_text(raw)
print('components, masks, old, pure, mixed, invalid',len(items),output['checked_masks'],
      old['load'],pure['load'],one['uncovered_old'],len(lost))
print(curve)

