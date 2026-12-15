"""Choose a categorical count; test the exact rule on larger world sets."""
from collections import Counter
from fractions import Fraction
from pathlib import Path
from itertools import combinations
from math import prod
import json,sys

HERE=Path(__file__).resolve().parent
sys.path.insert(0,str(HERE.parents[1]/'x/kg'))
import horizon,tilings,sensor


def raw():
    a=json.loads((HERE/'ten-audit.json').read_text())['rows']
    b=json.loads((HERE/'permutation-audit.json').read_text())['rows']
    N=json.loads((HERE/'ten.json').read_text())['N']
    assert N==json.loads((HERE/'permutation-audit.json').read_text())['N']
    x={r['n']:(r['order'],tuple(r['visible']),r['truth']) for r in a}
    y={}
    for r in b:
        f=r['factors']
        d=sorted(prod(s) for n in range(len(f)+1) for s in combinations(f,n)
                 if prod(s)**8<=N**3)
        y[r['n']]=(len(f),tuple(d),int(r['prime']))
        if r['n'] in x:
            assert y[r['n']]==x[r['n']]
    def data(w):
        rows={}
        key={}
        goal={}
        for i,(k,visible,truth) in w.items():
            i=str(i)
            rows[i]={c+str(d):v for d in visible for c,v in [('u',1),('p',(-1)**k)]}
            key[i]=k
            goal[i]=truth
        return dict(rows=rows,key=key,goal=goal)
    return data(x),data(y),data({**x,**y})


def branch(m):
    h=3*m//8
    shapes=tilings.parts(m,m)
    obs=tilings.columns(shapes,[(h,Fraction(1),0,0),(h,Fraction(-1),0,0)])
    rows={tilings.key(w):{} for w in shapes}
    for (i,s),col in obs.items():
        label='up'[i]+tilings.key(s)
        for w,x in col.items():
            rows[tilings.key(w)][label]=int(x)
    return dict(rows=rows,key={tilings.key(w):len(w) for w in shapes},
                goal={tilings.key(w):int(len(w)==1) for w in shapes})


def ancestry(*,external):
    data=json.loads((HERE/'intuition-input.json').read_text())
    paths=data['leaves'].copy()
    entries={}
    for k,path,op,args,source,usable in data['units']:
        paths[k]=path
        entries[k]=[k,op,args,None,dict(file=source),None,[]]
    # Include the external leaf as an item in both worlds. The historical
    # projection omits only its attribution, not its place in the queue.
    dep=horizon.dependencies(entries,paths,external=external)
    assert set(dep)==set(entries)|set(data['leaves'])
    counts=Counter()
    sample={}
    for a,b in combinations(sorted(dep),2):
        j=len(set(dep[a])&set(dep[b]))
        sample.setdefault(j,[a,b])
        counts[j]+=1
    # Collapse equal rows. The unknown audit queue has arbitrary multiplicities.
    exp=dict(rows={str(j):dict(all=1,sources=j) for j in counts},
             key={str(j):j for j in counts},goal={str(j):int(j>0) for j in counts})
    assert sum(counts.values())==len(dep)*(len(dep)-1)//2
    return dict(parent=data['parent'],counts=sorted(counts.items()),examples=sorted(sample.items()),
                design=sensor.solve(dict(domains=[exp],periods=[1,2,3])))


def expanded():
    old,new=[ancestry(external=mode) for mode in (False,True)]
    assert old['design']['periods'][1]['total']==2
    assert new['design']['bits']['total']==2 and not any(
        row['total'] for row in new['design']['periods'])
    # The old parity repair fails on actual program pairs, without replacement.
    sample=dict(new['examples'])
    left,right=[3,0],[1,2]
    used=[tuple(sample[i]) for i in left+right]
    assert len(set(used))==4
    def view(keys):
        return [len(keys),sum(keys),sum(k%2 for k in keys)]
    assert view(left)==view(right)
    assert sum(k>0 for k in left)!=sum(k>0 for k in right)
    return dict(expanded=new,rivals=[[sample[i] for i in s] for s in (left,right)],
                seen=view(left),targets=[sum(k>0 for k in s) for s in (left,right)])


def summary(domain):
    m=max(domain['key'].values())
    v=sensor.solve(dict(domains=[domain],periods=[1,2,3,4,5,6]))
    # A power condition on f(k) is equivalent to constraints on z^k.
    def allowed(x):
        def val(row):
            return sum(a*x[k] for k,a in row)
        return not any(map(val,v['zero'])) and all(map(val,v['nonzero']))
    def relabel(x):
        # Function of the goal alone, attainable without inspecting intermediates.
        return len(set(x[2:]))==1
    free=not v['nonzero']
    direct=sum(allowed(x) and relabel(x) for x in
               ([0,i]+[j]*(m-1) for i in (0,1) for j in (0,1)))
    # Only four truth functions when the target is 1_{k=1}.
    return dict(m=m,rows=len(domain['rows']),free=free,zero=v['zero'],nonzero=v['nonzero'],
                bits=v['bits']['total'],derived=v['bits']['total']-direct,
                min_period=next((r['mod'] for r in v['periods'] if r['total']),None),
                multiples_of_three=allowed([int(k%3==0) for k in range(m+1)]),
                outside=v['bits']['outside']['total'],
                only_trivial_rational=not free and not v['outside_possible'])


def run():
    a,b,c=raw()
    data=dict(domains=[a],periods=[1,2,3,4,5])
    first=sensor.solve(data)
    assert first['zero']==[[[2,1],[4,-1]]] and first['nonzero']==[[[1,4],[3,-5],[5,1]]]
    assert first['periods'][2]['selected']==[0]
    shapes=[summary(branch(m)) for m in range(4,17)]
    return data,dict(machine=first,transfer=list(map(summary,(a,b,c))),shapes=shapes,
            separate_calibration=sensor.solve(dict(domains=[a,b],periods=[2,3,4,5])),
            shared_calibration=sensor.solve(dict(domains=[c],periods=[2,3,4,5])),
            auditing=ancestry(external=False))


if __name__=='__main__':
    x,y=run()
    for name,reply in [('key-input',x),('joined-input',dict(domains=[raw()[2]],periods=[1,2,3,4,5])),
                       ('invent',y),('invent-extended',expanded())]:
        txt=json.dumps(reply,ensure_ascii=False,indent=2,sort_keys=True)+'\n'
        path=HERE/(name+'.json')
        if '--check' in sys.argv:
            assert path.read_text()==txt, path
        else:
            path.write_text(txt)
    print(y['transfer'],y['auditing']['counts'])
    for item in y['shapes']:
        print(*(item[k] for k in ('m','bits','free','multiples_of_three','derived','only_trivial_rational')))
