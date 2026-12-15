"""Recompile the segregation control too. See bridge.md for the lower bounds."""
from collections import Counter
from functools import lru_cache
from itertools import combinations_with_replacement
from pathlib import Path
import hashlib,json,sys
HERE=Path(__file__).resolve().parent
sys.path.insert(0,str(HERE.parents[1]/'x/kg'))
import intervene,stimulus,visibility

load=lambda p:json.loads((HERE/p).read_bytes())
C=load('reviews/scope-check.json')['components']
S=load('visible.json')['root']['old']
orig=set().union(*map(set,S))
Tset=set(S[78])
Rset=set(S[76]+S[77])
prices={x:y for c in C for x,y in zip(c['atoms'],c['dual'])}
assert sum(prices.values())==181
assert len(Tset)==6 and all(not Tset.intersection(t) for t in S[:78])
assert len(Rset)==7 and len(set(S[76])&set(S[77]))==4
assert all(not Rset.intersection(t) for i,t in enumerate(S) if i not in (76,77))


def choices(k):
    return [a for n in range(k+1)
            for a in combinations_with_replacement(range(1,7),n)]


def transfer_tables():
    """Array q lists obligation sizes, one per reassigned incumbent atom."""
    t={}
    for u in choices(6):
        t[u]=5*len(u)-sum(max(0,x-1-(6-len(u))) for x in u)
    r={}
    for U in choices(4):  # four shared RC3 atoms
        for V in choices(2):  # two private atoms on the longer edge
            for A in choices(1):  # private atom on the shorter edge
                s,d=4-len(U),2-len(V)
                i=int(d==0 and not A)
                paid=4*s+5*d+4*i
                paid+=sum(max(0,x-1-(s+d+i)) for x in U)
                paid+=min(l+sum(max(0,x-1-(l+d)) for x in V) for l in range(s+1))
                q=tuple(sorted(U+V+A))
                r[q]=max(r.get(q,-10**6),26-paid)
    return t,r


def projection():
    """Only the >2 singleton credits require fresh projected-cover checks."""
    out={}
    for c in C:
        a=set(c['atoms'])
        if a&(Tset|Rset) or max(c['dual'])<3:
            continue
        high={v for v in a if prices[v]>=3}
        E=[frozenset(S[j]) for j in c['edges']]
        for x in sorted(high):
            inc=[s for s in E if x in s]
            if prices[x]==4:
                assert len(inc)==1 and len(inc[0])==5 and high<=inc[0]
            if prices[x]==3 and len(inc)>1:
                assert all(prices[z]==4 for z in high-{x})
            elif prices[x]==3:
                assert len(inc[0])<=4
            P=[s-{x} for s in E]
            value=sum(sum(map(len,stimulus.local([P[j] for j in sorted(I)])[1]))
                      for I in intervene.components(P))
            out[x]=c['cost']-value
            assert out[x]<=6
    return out


@lru_cache(None)
def lower():
    t,r=transfer_tables()
    diag=projection()
    def residual(f,p,allow=range(1,7)):
        return max(v-sum(p[x] for x in q) for q,v in f.items() if set(q)<=set(allow))
    # Mixed case, shape (q-4)(q-5), transferring q-credits.
    h=[0,5,5,5,5,4,3]
    assert residual(t,h)==2 and residual(r,h)==1
    assert residual(r,h,range(1,6))==0
    # Independence control: all new probes either pure outside or pure old.
    p=[0,5,5,5,4,3,3]
    assert residual(t,p)==4 and residual(r,p)==2
    assert residual(t,p,[6])+residual(r,p,[6])<=4
    assert min(20-q*p[q] for q in range(7))==2
    exceptions=[[i,j] for i in range(7) for j in range(i,7)
                if 40-i*p[i]-j*p[j]<6]
    assert exceptions==[[6,6]]
    one={}
    for q in range(1,7):
        def rest(k):
            if q==6:
                return (5*k)//2
            if q==5 and k==1:
                return 2
            return p[q]*k
        one[q]=max(t[(q,)*i]+r[(q,)*j]+rest(q-i-j)
                   for i in range(q+1) for j in range(q-i+1))
    assert max(one.values())<=20
    return dict(projection=diag,one={str(k):v for k,v in one.items()},
                checked=[len(t),len(r)],exceptions=exceptions)


def value(n,s,mix=True):
    if not (4*s<=n<=6*s and s):
        raise ValueError('expected four to six outside atoms per new test on average')
    return (181+10*n-30*s if n>=5*s else
            181+8*n-20*s-(min(2,5*s-n) if mix else 0))


def design(outside,s,mix=True):
    n=len(outside)
    target=value(n,s,mix)
    if orig.intersection(outside) or len(set(outside))!=n:
        raise ValueError('outside labels must be fresh')
    t=min(2,max(0,5*s-n)) if mix else 0
    small=sorted(outside)
    groups=sorted((small[k::s] for k in range(s)),key=lambda L:(len(L),L))
    jobs=[c['probes'] for c in C if c['edges']!=[78]]
    fixed=[set() for _ in range(6)]
    for i,x in enumerate(sorted(Tset)):
        if i>=t:
            fixed[i].update(Tset-{x})
        else:
            bundle=groups[i]
            assert len(bundle)==4
            fixed[i].update(bundle)
            for j,y in enumerate(bundle,2):
                fixed[j].update(set(bundle)-{y})
                assert j>=t
            groups[i]=sorted(bundle+[x])
    jobs.append([sorted(u) for u in fixed])
    for g in groups[t:]:
        jobs.append([sorted(set(g)-{a}) for a in g])
    ctx=stimulus.align(jobs,6)
    menu=S+groups
    extract=stimulus.recipe(menu,ctx,orig.union(outside))
    loads=list(map(len,ctx))
    assert sum(loads)==target
    return dict(added=groups,contexts=ctx,extract=extract,load=loads,
                total=target,peak=max(loads),tight=6*(max(loads)-1)<target)


def grid(labels):
    n=len(labels)
    records=[]
    for s in range((n+5)//6,n//4+1):
        a=design(labels,s,True)
        b=design(labels,s,False)
        digest=lambda d:hashlib.sha256(json.dumps(d,sort_keys=True).encode()).hexdigest()
        records.append(dict(n=n,s=s,total=a['total'],load=a['load'],pure=b['total'],
            pure_load=b['load'],price_gap=b['total']-a['total'],tight=a['tight'],
            pure_tight=b['tight'],design=digest(a),control=digest(b)))
    return records


def readout(frame):
    info=visibility.scan(frame)
    plan=info['tree']
    assert info['summary']['full_unrestricted']
    assert plan['old']==S
    ts=[r['term'] for r in plan['table']]
    atoms=set().union(*map(set,ts))
    assert atoms=={ts[g['terms'][0]][0] for g in plan['tasks'].values()
                   if len(g['terms'])==1 and len(ts[g['terms'][0]])==1}
    return sorted(atoms-orig)


def held():
    data=load('visible-input.json')
    delta=load('bridge-delta.json')
    assert not data[1].keys() & delta['nodes'].keys()
    data[1].update(delta['nodes'])
    return data


def emit(frame,s,mix):
    outside=readout(frame)
    res=design(outside,s,mix)
    goals=visibility.scan(frame)['tree']
    res['goals']={k:[goals['table'][j]['term'] for j in goal['terms']]
                  for k,goal in goals['tasks'].items()}
    res['menu']=S+res.pop('added')
    return res


def run():
    baseline=readout(load('visible-input.json'))
    assert len(baseline)==176
    tests=[q for n in range(176,185) for q in grid(baseline+['test-'+str(k) for k in range(n-176)])]
    print('cases',len(tests),'peak gaps',[sum(not row[k] for row in tests) for k in ('tight','pure_tight')])
    print('first residual',next((r for r in tests if not r['tight']),None))
    assert all(t['tight'] and t['pure_tight'] for t in tests)
    frame=held()
    test=readout(frame)
    actual=grid(test)
    import stimulate
    checks=[stimulate.verify(emit(frame,k,mode)) for mode in (False,True) for k in (30,36,44)]
    return dict(checked=lower(),trials=tests,first=design(baseline,36),
                appendix=dict(added=sorted(set(test)-set(baseline)),grid=actual,tests=checks,
                              topology=visibility.scan(frame)['summary']))


if __name__=='__main__':
    if any(k in sys.argv for k in ('--live','--emit','--held')):
        if '--live' in sys.argv:
            import atlas
            frame=atlas.dataset()
        else:
            frame=held() if '--held' in sys.argv else load('visible-input.json')
        if '--emit' in sys.argv:
            n=int(sys.argv[sys.argv.index('--emit')+1])
            print(json.dumps(emit(frame,n,'--pure' not in sys.argv)))
        else:
            print(json.dumps(grid(readout(frame)),indent=1))
    else:
        data=run()
        path=HERE/'bridge.json'
        raw=json.dumps(data,sort_keys=True,separators=(',',':'))+'\n'
        if '--check' in sys.argv:
            assert path.read_text()==raw
        else:
            path.write_text(raw)
