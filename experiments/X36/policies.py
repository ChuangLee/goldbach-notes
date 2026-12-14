"""Freeze pricing before asking any new lower questions."""
from collections import Counter
from math import prod
from pathlib import Path
from tempfile import TemporaryDirectory
from time import monotonic
import json
import os
import resource
import subprocess

from layouts import HERE,read,emit,layouts,catalog
from compile_sites import truth,minimal


def mask(g,m=1):
    return sum(1<<w for w,r in enumerate(g) if r>=m)


def exposure():
    grid=read('layouts')
    main=list(layouts(grid))
    extra=list(layouts(dict(requests=grid['requests']+grid['overflow'])))
    assert main==extra[:len(main)]
    old=read('../X35/policies')
    return main,extra,old


def compile_graph(jobs,orders=False,priority=None):
    assert all(len(g)==16 and 0<max(g)<=2 and sum(g)<=(32 if orders else 24) for g in jobs)
    assert read('weighted-plan')['priors']==[[1,4],[1,2],[3,4]]
    raw=' '.join(map(str,truth(65535)))+'\n'+''.join(f'{mask(d)} {mask(d,2)}\n' for d in jobs)
    with TemporaryDirectory() as temp:
        exe=Path(temp)/'residual'
        subprocess.run([os.environ.get('CXX','c++'),'-std=c++17','-O3','-Wall','-Wextra',
                        str(HERE/'residual.cpp'),'-o',exe],check=True)
        t=monotonic()
        args=[exe,'--orders'] if orders else [exe]
        if priority is not None:
            assert not orders
            args.extend(['--priority',priority])
        lines=subprocess.check_output(args,input=raw,text=True).splitlines()
        print('plan seconds',round(monotonic()-t,4),
              'max child RSS',resource.getrusage(resource.RUSAGE_CHILDREN).ru_maxrss)
    return lines


def build():
    main,extra,old=exposure()
    jobs=extra+[tuple(m['counts']) for m in old]
    lines=compile_graph(jobs)
    states,moves,eligibility=map(int,lines[0].split())
    sizes=list(map(int,lines[1].split()))
    assert len(sizes)==len(jobs) and len(lines)==2+3*len(jobs)
    sections={}
    for name,b in [('orbit',37),('main',len(main)),('extended',len(extra)),('all',len(jobs))]:
        sections[name]=[b,sum(prod(x+2 for x in g if x) for g in jobs[:b]),sizes[b-1]]
    print(sections,'moves',moves,'eligibility',eligibility)
    programs=[list(map(json.loads,lines[2+j*len(jobs):2+(j+1)*len(jobs)])) for j in range(3)]
    for i,baseline in enumerate(old,len(extra)):
        fair=programs[1][i]
        assert all(baseline[k]==fair[k] for k in fair),i
    before,entries,nodes=pack(extra,programs)
    print('instructions',before,len(nodes),'old identical',len(old))
    for tag,a,b in [('one',0,37),('main',0,len(main)),('outside',len(main),len(extra))]:
        for j in range(3):
            results=Counter()
            for k in range(a,b):
                q=entries[k]['prices'][j]
                results[(q['loss'][0]<q['loss'][3],*q['interrupt'])]+=1
            print(tag,j,results)
    return dict(sections=sections,states=states,moves=moves,eligibility=eligibility,
                programs=before,entries=entries,nodes=nodes,checked_fair=len(old))


def pack(extra,programs):
    lookup={}
    nodes=[]
    entries=[]
    before=0
    for i,counts in enumerate(extra):
        prices=[]
        for j in range(3):
            row=programs[j][i]
            assert row['mass']==(2 if j==1 else 4)**sum(counts)
            remap={x:x for x in range(-8,0)}
            for t,(q,w,a,b) in enumerate(row.pop('nodes')):
                before+=1
                key=(q,w,remap[a],remap[b])
                if key not in lookup:
                    lookup[key]=len(nodes)
                    nodes.append(list(key))
                remap[t]=lookup[key]
            row['root']=[remap[r] for r in row['root']]
            row['minimal']=minimal(row['menus'])
            prices.append(row)
        entries.append(dict(u=mask(counts),counts=list(counts),prices=prices))
    return before,entries,nodes


def policy(data,i,j):
    row=data['entries'][i]
    return dict(nodes=data['nodes'],counts=row['counts'],**row['prices'][j])


if __name__=='__main__':
    emit('policies',build())
