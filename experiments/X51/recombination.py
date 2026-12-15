"""Real recombinations. Calibration N=1155000, the next sixteen held out."""
from collections import Counter
from itertools import combinations
from math import gcd,isqrt,prod,comb
from pathlib import Path
from fractions import Fraction
import json,sys
import prototype
import recombine,repair,quotient

HERE=Path(__file__).resolve().parent
SEED=1155000


def exact(N):
    change=prototype.create(N)
    if change is None:
        return dict(N=N,generated=False),None
    W=set(change['common']+change['first']+change['second'])
    S=isqrt(N)
    rows={N-p:r for p,r in prototype.transfer.addresses(N)}
    def tags(x):
        return {q for q in rows[x] if q<=S}
    seeds=[[str(i) for i in change['common']+change[k]] for k in ('first','second')]
    graph=[[str(x),str(y),str(gcd(x,y))] for x,y in combinations(sorted(W),2) if gcd(x,y)>1]
    universe=set().union(*(tags(x) for x in W))
    available={str(i):list(map(str,sorted(tags(i)&universe))) for i in rows if i not in W}
    active={i:t for i,t in available.items() if len(t)>1}
    data=dict(seeds=seeds,tags={str(i):list(map(str,sorted(tags(i)))) for i in sorted(W)},
              edges=graph,anchors=active)
    menu=recombine.generate(data)
    # Only now attach target counts. Neither the true values nor the two
    # generative switches are supplied to closure, graph tests or matching.
    truth={str(i):int(len(rows[i])==1) for i in W}
    findings=recombine.evaluate(menu,truth)
    def direct(indices):
        X=list(map(int,indices))
        # Use actual integer divisibility, including composite divisors.
        return [[sum(int(n%d==0) for n in X) for d in range(1,S+1)],
                sorted(gcd(x,y) for x,y in combinations(X,2)),
                sorted(sum(gcd(x,y)>1 for y in X)-1 for x in X)]
    view=direct(menu['worlds'][0])
    assert all(direct(t)==view for t in menu['worlds'])
    assert all(len(tags(x))<2 or prod(sorted(tags(x))[:2])>S for x in W)
    # No cost-one extra tags can change the outcome.
    assert findings['seed']['possible'] and findings['seed']['load']==3
    assert not findings['all_inputs']['possible'] and not findings['full_graph']['possible']
    assert findings['same_graph'] is not None
    note=dict(N=N,generated=True,rows=len(rows),proposal=change,shapes=menu['tried'],
              kept=len(menu['worlds']),classes=len(set(x[0] for x in menu['graphs'])),
              answer=Counter(findings['task']),equivalent=findings['same_graph'],
              first=findings['seed']['query'],available=len(available),
              useful=sum(len(set(r[1]))>1 for r in menu['external']),active=len(active),
              fixed=findings['alone']['possible'],with_graph=findings['outside']['possible'])
    if note['fixed']:
        plan=findings['alone']
        assert plan['calls']==1 and plan['load']==2
        key=plan['query'][0]
        i,r=json.loads(key)
        marks=active[i]
        prices=[a*b for a,b in combinations(map(int,marks),2)]
        counts=[]
        for t in menu['worlds']:
            measures=[sum(int(j)%d==0 for j in t) for d in prices]
            assert sum(measures)==plan['codebook'][key][len(counts)]
            result=repair.respond(plan,[[None,{key:sum(measures)}]])
            assert result['answer']==findings['task'][len(counts)]
            counts.append(measures)
        # Extend beyond the seed universe. The old zero coordinates forbid
        # all rows containing a foreign small factor or a short pair.
        # A certificate on all remaining types also applies to any nonnegative
        # weights, and does not use the graph or a fixed intersection.
        types=Counter()
        for x in rows:
            short=sorted(tags(x))
            if not set(short)<=universe or len(short)>=2 and short[0]*short[1]<=S:
                continue
            types[tuple(short)]+=1
            assert (not short)==(len(rows[x])==1)
        matrix=[]
        for short in sorted(types):
            a={'1':1,**{str(q):1 for q in short}}
            a['read']=comb(len(set(short)&set(map(int,marks))),2)
            matrix.append([str(short),1,a,[int(not short)]])
        report=quotient.observe(dict(columns=['prime'],rows=matrix),[])
        kernel=None
        if not report['rank']:
            d=quotient.Design(dict(columns=['prime'],rows=matrix,base=[t[0] for t in matrix]))
            kernel=d.decide({j:y for j,c,a,[y] in matrix})['kernel']
            assert all(sum(Fraction(kernel.get(k,0))*t for k,t in a.items())==v[0]
                       for j,c,a,v in matrix)
            kernel={k:v for k,v in kernel.items() if v!='0'}
        note.update(sensor=[int(i),marks],requires=prices,transfer=kernel is not None,
                    constraint=kernel,extension_rows=sum(types.values()),types=len(types))
        for L in (plan,findings['outside']):
            assert L['calls']==1
    return note,dict(data=data,target=truth)


def collect():
    records=[]
    for j in range(17):
        row,seed=exact(SEED+2310*j)
        if j==0:
            sample=seed
        records.append(row)
    tally={k:sum(bool(r.get(k)) for r in records[1:])
           for k in ['generated','fixed','with_graph','transfer']}
    return dict(held=tally,records=records),sample


if __name__=='__main__':
    out,sample=collect()
    for k,data in [('recombination',out),('recombination-input',sample)]:
        dest=HERE/(k+'.json')
        encoded=json.dumps(data,ensure_ascii=False,indent=2,sort_keys=True)+'\n'
        if '--check' in sys.argv:
            assert dest.read_text()==encoded
        else:
            dest.write_text(encoded)
    print(out['held'])
    print(out['records'][0])
    for r in out['records'][1:]:
        print(*(r.get(k) for k in ['N','kept','classes','active','useful','fixed','transfer']))
