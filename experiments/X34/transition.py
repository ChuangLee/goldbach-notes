"""Keep a new-file prediction independent of the last few reads of the last file."""
from collections import Counter,defaultdict
from functools import lru_cache
import json
import subprocess
from address_replay import (read,write,archive,graph,sequence,atlas,address,terms,experience,
                            conclusion,BUDGET,SLOTS,observations)
from verify import HERE

PLAN=read('transition-plan')


@lru_cache(2)
def other_library(a,kind):
    age=address.arrival(atlas.ROOT,a)
    il=graph(dict(archive(a,'x/il')))
    facts={}
    links=defaultdict(set)
    if subprocess.check_output(['git','ls-tree','-d',a,'x/kg/surveys'],cwd=atlas.ROOT):
        for file,raw in archive(a,'x/kg/surveys'):
            if not file.endswith('.json'):
                continue
            s=json.loads(raw)
            for n,f in enumerate(s['facts']):
                k,r=conclusion.normalize(s,f)
                facts[k]=address.as_fact(r,s['id']+'.json',n)
                for v in r['sources']:
                    if v.startswith('il:') and v in il['nodes']:
                        links[k].add(v)
                        links[v].add(k)
    return il,facts,links,age


def foreign(a,kind,file,q):
    il,facts,links,age=other_library(a,kind)
    if kind=='il':
        rows={k:r for k,r in facts.items() if r['file'].split('-')[0]!=file[:-3]}
        edges=[(k,'inspired_by',v) for k,r in rows.items() for v in r['refs'] if v in rows]
    else:
        rows={k:r for k,r in il['nodes'].items() if r['file']!=file.split('-')[0]+'.il'}
        edges=[e for e in il['edges'] if e[0] in rows and e[2] in rows]
    if not rows:
        return {},links
    opinions=address.Readers(rows,edges,age).predict(q)
    return address.mix(opinions,address.uniform(opinions)),links


def test(kind):
    old=read('address-'+kind)
    meta={}
    for a,b,oldset,new in sequence(kind):
        for k,r in new['nodes'].items():
            meta[(b,k)]=a,r['file'],r['claim']
    total=defaultdict(Counter)
    details=[]
    previous=None
    weights=None
    for rev,k,rows,models,y in observations(kind,Counter()):
        a,file,q=meta[(rev,k)]
        if not weights:
            weights=address.uniform(models)
        if previous!=file:
            weights=address.restart(weights)
            previous=file
        p=address.mix(models,weights)
        f,links=foreign(a,kind,file,q)
        z=address.transfer(p,f,links)
        v=old['rows'][len(details)]
        assert v['id']==k and v['wanted']==y
        detail={'id':k,'available':bool(f),'targets':y}
        for name,prob in [('reset',p),('paired',z)]:
            m=address.measure(prob,y)
            cards,used,_=address.priced(rows,address.ordered(prob),BUDGET)
            dest=total[name]
            hits=set(y)&set(m['top'])
            prior=set(v['predictions']['switch']['top']) if name=='reset' else set(detail['reset']['top'])
            dest.update(bits=m['bits'],hits=m['hits'],found=len(set(y)&{r[0] for r in cards}),
                        bytes=used,loss=len(set(y)&(prior-set(m['top']))),gain=len(hits-prior))
            detail[name]=m
        details.append(detail)
        weights=address.update(weights,models,y)
    assert len(details)==len(old['rows'])
    for v in total.values():
        v['bits']=round(v['bits'],5)
    print(kind,dict(total))
    return dict(values=total,rows=details,posterior={k:round(v,12) for k,v in weights.items()})


def diagnosis():
    d=PLAN['diagnosis']
    a=d['base']
    il,facts,links,age=other_library(a,'il')
    with open(HERE/'transition-plan.json') as h:
        assert d==json.load(h)['diagnosis']
    both={}
    for q in (d['draft'],'第一个正位后未读邻居的询问顺序能否按概率选择'):
        probs={}
        for kind,rows,edges in [('il',il['nodes'],il['edges']),('fact',facts,
                                [(k,'inspired_by',v) for k,r in facts.items() for v in r['refs'] if v in facts])]:
            models=address.Readers(rows,edges,age).predict(q)
            w=read('address-'+kind)['posterior']['switch']
            probs[kind]=dict(inherited=address.mix(models,w),reset=address.mix(models,address.restart(w)),
                             equal=address.mix(models,address.uniform(models)))
        out={}
        for name,t,other in [('il',d['anchor'],'fact'),('fact',d['paired'],'il')]:
            p=probs[name]
            p['paired']=address.transfer(p['reset'],probs[other]['equal'],links)
            out[name]={r:address.ordered(v).index(t)+1 for r,v in p.items()}
        both[q]=out
    print(both)
    return both


if __name__=='__main__':
    write('transition',dict(diagnosis=diagnosis(),il=test('il'),fact=test('fact')))
