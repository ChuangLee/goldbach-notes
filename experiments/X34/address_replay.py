"""Replay only stored text. Old versions of the software are never executed."""
from collections import Counter,defaultdict
from math import fsum
from pathlib import Path
import json
import subprocess
import sys

from history import archive,graph
from mine import HERE,atlas,write
from verify import read
import address
import experience
import conclusion
import terms

BASE=read('address-plan')['base']
SLOTS=5
BUDGET=1200


def factview(rev):
    rows={}
    links=[]
    for name,raw in archive(rev,'x/kg/surveys'):
        if name.endswith('.json'):
            s=json.loads(raw)
            for n,f in enumerate(s['facts']):
                k,r=conclusion.normalize(s,f)
                rows[k]=address.as_fact(r,Path(name).name,n)
                links.extend([k,'inspired_by',b] for b in rows[k]['refs'])
    return dict(nodes=rows,edges=links)


def sequence(kind):
    if kind=='il':
        cuts=read('reading-plan')['cuts']
        def view(h):
            return graph(dict(archive(h,'x/il')))
    else:
        cuts=subprocess.check_output(['git','log','--format=%H','--reverse',BASE,'--','x/kg/surveys'],
                                     text=True,cwd=atlas.ROOT).splitlines()
        view=factview
    data=view(cuts[0])
    for a,b in zip(cuts,cuts[1:]):
        fresh=view(b)
        yield a,b,data,fresh
        data=fresh


def observations(kind,counts):
    for a,b,old,new in sequence(kind):
        age=address.arrival(atlas.ROOT,a)
        available=old['nodes']
        groups=defaultdict(list)
        for k,r in new['nodes'].items():
            groups[r['file']].append((r['n'],k,r))
        for file,rows in sorted(groups.items()):
            visible={k:v for k,v in available.items() if (file!=v['file'] if kind=='il'
                     else file.split('-')[0]!=v['file'].split('-')[0])}
            edges=[e for e in old['edges'] if e[0] in visible and e[2] in visible]
            context=[]
            reads=[]
            model=None
            for n,k,r in sorted(rows):
                prior=address.labels(r)
                seen=set(reads)
                known=[u for u in prior if u in visible]
                fresh=[u for u in known if u not in seen]
                if k not in available:
                    counts.update(rows=1,links=len(prior),unavailable=len(prior)-len(known),
                                  first=len(fresh),repeat=len(known)-len(fresh))
                    if fresh:
                        if model is None:
                            model=address.Readers(visible,edges,age)
                        # No current labels or annotations enter this call.
                        preds=model.predict(r['claim'],context,reads)
                        assert all(set(v)==set(visible)-seen for v in preds.values())
                        assert all(abs(fsum(v.values())-1)<1.e-12 for v in preds.values())
                        yield b,k,visible,preds,fresh
                context.append(r['claim'])
                reads.extend(known)


def baseline_il():
    return {v['id']:v for trial in read('reading')['trials'] for v in trial['rows'] if v['fresh']}


def run(kind):
    compare=baseline_il() if kind=='il' else {}
    counts=Counter()
    w={}
    first={}
    details=[]
    totals=defaultdict(Counter)
    coeff={}
    for rev,k,rows,models,y in observations(kind,counts):
        if not w:
            for name in ['equal','static','switch']:
                w[name]=address.uniform(models)
        preds=dict(models)
        for name,weights in w.items():
            preds[name]=address.mix(models,weights)
        v={}
        for name,p in preds.items():
            m=address.measure(p,y)
            pile=totals[name]
            pile.update(hits=m['hits'],bits=m['bits'],queries=int(m['hits']>0))
            if name in ('prefix','time','lexical','equal','static','switch'):
                body,used,_=address.priced(rows,address.ordered(p),BUDGET)
                keys={r[0] for r in body}
                m.update(bytes=used,delivered=len(keys),found=len(keys&set(y)))
                pile.update(found=m['found'],bytes=used,delivered=len(keys))
                v[name]=m
        old=v['prefix']['top']
        if kind=='il':
            row=compare.pop(k)
            assert row['fresh']==y
            old=row['five']['unseen']
            totals['prior_ensemble'].update(hits=len(set(old)&set(y)))
            totals['prior_prefix'].update(hits=len(set(row['five']['prefix_new'])&set(y)))
            if old!=v['switch']['top']:
                counts['changed']+=1
        if set(y)&set(old)-set(v['switch']['top']):
            first.setdefault('loss',k)
        if set(y)&set(v['switch']['top'])-set(old):
            first.setdefault('gain',k)
        details.append(dict(id=k,end=rev[:9],wanted=y,predictions=v,previous=old))
        # The entire query was scored with the same old weights.
        for name,alpha in [('static',0),('switch',1/16)]:
            w[name]=address.update(w[name],models,y,alpha)
        coeff={name:{k:round(x,12) for k,x in v.items()} for name,v in w.items()}
    assert not compare
    if kind=='il':
        assert counts['first']==69 and totals['prior_ensemble']['hits']==25
    for v in totals.values():
        if 'bits' in v:
            v['bits']=round(v['bits'],5)
    a=totals['switch']
    old=totals['prefix']
    adopt=a['hits']>(25 if kind=='il' else old['hits']) and a['bits']<old['bits']
    print(kind,counts,len(details),first,adopt,flush=True)
    for k in ['uniform','prefix','text','time','lexical','history','equal','static','switch']:
        print(k,totals[k])
    return dict(kind=kind,counts=dict(counts),first=first,adopt=adopt,methods=totals,
                posterior=coeff,rows=details,bytes=BUDGET)


if __name__=='__main__':
    if not __debug__:
        raise SystemExit('enable assertions')
    for k in sys.argv[1:] or ['il','fact']:
        if k not in ('il','fact'):
            raise ValueError(k)
        write('address-'+k,run(k))
