"""Executable counterexamples and recursive assessments, separate from the solver."""
from collections import Counter
from itertools import combinations,product
from math import gcd,isqrt,comb
from hashlib import sha256
from pathlib import Path
import sys,json

from extra import HERE,once,transfer
import ability,repair,withdraw,quotient

def frozen(v):
    return json.dumps(v,sort_keys=True,ensure_ascii=False,separators=(',',':'))


def cases():
    a=[['@','read-x',1,[0,1,1],None],['@','read-y',1,[0,0,1],None]]
    old=dict(worlds=['a','b','c'],budget=2,actions=a)
    new=dict(old,actions=a+[['@','preserve-x',1,[0,1,1],'@']])
    request=dict(system=old,task=[0,1,2],tests=[
        ['constant',[1,1,1],0],['snapshot',[0,1,1],1],['costly',[0,1,2],3]])
    obs=[[None,{'snapshot':1}],0]
    methods=[]
    raw=[[0,*row] for row in product(range(2),repeat=3) if any(row)]
    for row in [[0,0,1,2],[0,1,0,2],[0,1,2,0],[0,1,1,2]]:
        actions=[['@',str(i),1,t,None] for i,t in enumerate(raw+[row])]
        methods.append(dict(worlds=list('abcd'),budget=1,actions=actions))
    tables=json.loads((HERE/'reviews/intrinsic.json').read_text())['real'][1]
    data=tables['source']
    twins=[[a+b for a,b in zip(data,t['delta'])] for t in tables['states']]
    assert len(twins)==2 and twins[0]==data
    ports=list(map(str,tables['holes']))
    def prior(row):
        return [sum(v for k,v in enumerate(row) if k&i==i) for i in range(16) if i.bit_count()<=2]
    base=[prior(row) for row in twins]
    assert base[0]==base[1]
    real=dict(system=dict(worlds=['prime','reassigned'],budget=0,given=base,actions=[]),
              task=[t[-1] for t in twins],counts=dict(ports=ports,tables=twins))
    return dict(methods=methods,irreversible=request,observed=obs,copy=new,
                irregular=once(3258,14,4)[1],capacity=real)


def arithmetic(n):
    # These two pairs are from the independent search. The second uses all
    # prime p in the interval, including repeated factors in n-p.
    if n==262144:
        common=[194291,186491,192653]
        A=[196037,176213,177677]
        B=[175667,188813,193217]
    elif n==262322:
        A=[185803,174901,175633]
        B=[179713,193801,194743]
        common=[n-p for p in range(n//4+1,n//3+1) if n-p not in A+B and prime(p)]
    else:
        raise ValueError('unknown pair')
    assert all(n//4<n-x<=n//3 and prime(n-x) for x in common+A+B)
    assert len(set(common+A+B))==len(common+A+B)
    assert [x%210 for x in A]==[x%210 for x in B]
    def reports(row):
        return [[sum(x%d==0 for x in row) for d in range(1,isqrt(n)+1)],
                sorted(gcd(x,y) for x,y in combinations(row,2)),
                [sorted(gcd(x,y) for y in row) for x in common]]
    left=reports(A)
    assert left==reports(B)
    signature=sha256(frozen([common,left]).encode()).hexdigest()
    # common/common is unchanged, all common columns agree point by point,
    # and the within-block histogram agrees. Sum effects at unidentified roots.
    tables=[]
    outcomes=[]
    stats=[]
    for tail in (A,B):
        vertices=tail+common
        values=[sum(gcd(x,y)>1 for y in vertices)-1 for x in vertices]
        degrees=Counter(values)
        tables.append([[v,[d]] for d,v in sorted(degrees.items())])
        outcomes.append(sum(prime(x) for x in vertices))
        stats.append(dict(changed=tail,degree=values[:3],isolated=degrees[0],
                          edges=sum(values)//2,wedges=sum(comb(v,2) for v in values)))
    assert stats[0]['edges']==stats[1]['edges']
    assert stats[0]['wedges']!=stats[1]['wedges']
    assert outcomes[0]!=outcomes[1]
    data=dict(system=dict(worlds=['A','B'],budget=0,given=[signature]*2,actions=[]),
              task=outcomes,stars=dict(ports=['gcd>1'],rows=tables,max=4))
    return data,dict(N=n,size=len(vertices),common=len(common),raw=stats,outcomes=outcomes)


def prime(x):
    return x>=2 and all(x%p for p in range(2,isqrt(x)+1))


def assess(worlds):
    raw=list(map(ability.reach,worlds['methods']))
    diff=ability.contrast(*raw[:2])
    assert diff['old']==diff['new']==[1,7,1,0] and diff['test']['classes']==3
    judges={}
    details=[]
    for side in ('first','last','both'):
        s=ability.examine(raw,dict(names=list('ABCD'),budget=1,side=side))
        assert len({frozen(r) for r in s['given']})==1
        judges[side]=ability.reach(s)
        details.append(s['actions'])
    left,right=judges['first'],judges['last']
    rerun=ability.contrast(left,right)
    assert rerun['old']==rerun['new'] and rerun['test']['classes']==2
    better=[ability.contrast(judges[k],judges['both']) for k in ('first','last')]
    assert all(not any(r['lost']) and sum(r['gain'])==1 for r in better)
    s=ability.examine([left,right],dict(names=['first','last'],budget=1))
    assert len(s['actions'])==2 and s['given'][0]==s['given'][1]
    direct=ability.score(ability.reach(s),['first','last'])
    assert direct['possible'] and direct['cost']==1
    reports={}
    for case in ['irreversible','capacity','pair','extended']:
        r=repair.run(worlds[case])
        assert r['possible']
        reports[case]={k:r[k] for k in ['cuts','history','load','query','codebook','cost']}
    assert reports['irreversible']['cuts']==[list('abc')]
    assert reports['capacity']['load']==3 and reports['pair']['load']==reports['extended']['load']==2
    unchanged=repair.run(dict(worlds['irreversible'],tests=[]))
    assert not unchanged['possible'] and unchanged['unsplit']==list('abc')
    t=repair.run(worlds['irreversible'])
    assert repair.respond(t,worlds['observed'][:1])['ask']=='read-y'
    assert repair.respond(t,worlds['observed'])==dict(answer=1,spent=1)
    a=ability.reach(worlds['irreversible']['system'])
    b=ability.reach(worlds['copy'])
    assert ability.score(a,list('abc'))['loss']==1
    assert ability.score(b,list('abc'))['loss']==0
    return dict(initial=diff,judges=details,opposition=rerun,
                better=[r['gain'] for r in better],final=s,repairs=reports,copy=ability.contrast(a,b))


def save(name,value):
    dest=HERE/(name+'.json')
    raw=frozen(value)+'\n'
    if '--check' in sys.argv:
        assert dest.read_text()==raw,name
    else:
        dest.write_text(raw)


if __name__=='__main__':
    worlds=cases()
    records=[]
    for k,n in [('pair',262144),('extended',262322)]:
        worlds[k],stat=arithmetic(n)
        records.append(stat)
    save('worlds',worlds)
    out=assess(worlds)
    save('systems',dict(out,records=records))
    print('arity',out['initial']['test']['classes'],out['opposition']['test']['classes'])
    for k,r in out['repairs'].items():
        print(k,r['query'],r['codebook'])
    print(records)
