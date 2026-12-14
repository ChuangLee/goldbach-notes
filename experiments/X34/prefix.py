"""Compile from public data, then pay for a single scale at each visited node."""
from collections import Counter
from mine import write
from verify import read
from decode_scale import evaluate,groups,stats,table
from menu_scale import bits,family,members

import observe
import observer
import ordered


SIX=['rev:'+s for s in ('CAP','GEN','HLp','LIO','PAN','W')]
PROBES={q:[bits(p) for p in g] for q,g in family(4).items()}


def research():
    g=observer.branches(observe.snapshot('2a61b1e')[1])
    pop=ordered.population(g,SIX)
    assert len(pop['labels'])==32 and pop['atoms']==51
    tests=dict(direct=dict(direct=True),free=dict(share=True),
               uniform=dict(uniform=True,share=True),flat=dict(uniform=True,direct=True))
    tests.update(('cap'+str(i),dict(cap=i,share=True)) for i in (5,6,7,8))
    plans={}
    for name,opts in tests.items():
        a=ordered.solve(pop,opts)
        print(name,a['loss']/a['mass'],a['unrestricted']/a['mass'],a['depth'],len(a['probes']),
              len(a.get('shared',{}).get('probes',[])),flush=True)
        plans[name]=a
    return dict(groups={k:g[k] for k in SIX},population=pop,plans=plans)


def alphabet(pop):
    a=ordered.Labels(pop['labels'],pop['weights'])
    x,y,z=a.raw
    assert pop['order']==['1','2','3']
    scales={x:1,y:2,z:3,y&z:5,y|z:6}
    assert set(scales)=={a.full^s for s in a.ideals(a.full)[1:-1]} and len(scales)==5
    return scales


def compile_all(rows):
    counts=Counter()
    hist={k:Counter() for k in ('depth','types','shared','gap','capgap')}
    out=[]
    for row in rows:
        u=row['u']
        pop=ordered.population(table(u))
        scales=alphabet(pop)
        best=ordered.solve(pop,dict(share=True))
        cap=ordered.solve(pop,dict(cap=3,share=True))
        direct=ordered.solve(pop,dict(direct=True))
        size=row['size']
        m=best['mass']
        assert direct['mass']==cap['mass']==m==1<<pop['atoms']
        times=(1<<u.bit_count())//m
        counts.update({k:size*times*v for k,v in dict(states=m,three=3*m,direct=direct['loss'],
                      cap=cap['loss'],free=best['loss'],lower=best['unrestricted'],
                      bounded=cap['unrestricted']).items()})
        for k,v in dict(depth=best['depth'],types=len(best['probes']),shared=len(best['shared']['probes']),
                        gap=best['loss']-best['unrestricted'],capgap=cap['loss']-cap['unrestricted']).items():
            hist[k][v]+=size
        out.append(dict(u=u,size=size,population=pop,scales=[list(k) for k in sorted(scales.items())],
                        plans=dict(direct=direct,cap=cap,free=best)))
    return dict(cases=out,counts=counts,hist={k:stats(v) for k,v in hist.items()})


def execute(case,safe):
    scales=dict(case['scales'])
    out=[]
    for name in ('direct','cap','free'):
        plan=case['plans'][name]
        inferred,trace=ordered.run(plan.get('shared',plan)['tree'],
            lambda k:any(p&safe==p for p in PROBES[scales[k]]))
        calls=[[scales[k],answer] for k,answer in trace]
        out.append([inferred,calls])
    assert all(i==out[0][0] for i,_ in out)
    return out[0][0],[p for _,p in out]


def assay(rows,compiled,spec):
    policies={r['u']:r for r in compiled['cases']}
    grid=evaluate(groups(rows),spec)
    for name,data in grid.items():
        totals=Counter()
        data['calls']=[]
        data['prior']=[]
        for n,i,v,u,s,marked,pairs,ans,price in data['records']:
            case=policies[u]
            inferred,calls=execute(case,s)
            assert case['population']['labels'][inferred]==ans
            data['calls'].append(calls)
            data['prior'].append([case['population']['atoms']]+[
                case['plans'][key]['loss'] for key in ('direct','cap','free')])
            a,b,c=map(len,calls)
            totals.update(direct=a,cap=b,free=c,wins=int(c<a),ties=int(c==a),losses=int(c>a))
        data['paid']=totals
        print(name,totals,flush=True)
    return grid


if __name__=='__main__':
    rows=read('decode')['cases']
    result=compile_all(rows)
    print(result['counts'],result['hist'],flush=True)
    result['research']=research()
    labels=result['cases'][0]['population']['labels']
    ex=dict(labels=labels,weights=[1,1,1,10,1])
    result['interior']=dict(data=ex,plan=ordered.solve(ex,{}))
    write('prefix',result)
    write('prefix-grid',assay(rows,result,read('prefix-plan')['grid']))
