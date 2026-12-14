"""Rolling old/new replay. New document prefixes include unscored lines.
No source code from an older revision is run. No current-line citation is a feature.
"""
from collections import Counter
from functools import lru_cache
from history import archive,graph
from mine import HERE,write
from verify import read
import experience
import recall

MODES=['claim','prefix','recent','fit','session','unseen','handles','prefix_new','claim_new','session_new']


@lru_cache(2)
def snapshot(h):
    return graph(dict(archive(h,'x/il')))


def replay(a,b):
    past=snapshot(a)
    rows=past['nodes']
    new=snapshot(b)['nodes']
    learner=experience.Rank(rows)
    model=learner.fit()
    cases=[]
    cache={}
    for key,r,context,earlier in experience.earlier(new):
        f=r['file']
        if key in rows:
            continue
        expected=[u for u in experience.readings(r) if u in rows and rows[u]['file']!=f]
        if not expected:
            continue
        if f not in cache:
            visible={k:v for k,v in rows.items() if v['file']!=f}
            edges=[e for e in past['edges'] if e[0] in visible and e[2] in visible]
            cache[f]=recall.Memory(dict(nodes=visible,edges=edges))
        old=cache[f]
        q=experience.clean(r['claim'])
        prev=[k for k in earlier if k in old.rows]
        order=learner.rank(model,q,context,prev,f)
        order['claim']=old.context(q,[])
        order['prefix']=old.context(q,context)
        order['recent']=experience.unique([*reversed(prev),*order['prefix']])
        menu=experience.split(order,order['prefix'],order['claim'],prev)
        order['unseen']=menu['fresh']
        order['handles']=menu['revisit']
        for who in ('prefix','claim','session'):
            order[who+'_new']=[v for v in order[who] if v not in set(prev)]
        assert all(k in old.rows for v in order.values() for k in v)
        cases.append(dict(id=key,file=f,at=r['n'],prefix=len(context),reads=len(set(prev)),
                          labels=expected,fresh=[u for u in expected if u not in prev],
                          five={name:order[name][:5] for name in MODES}))
    return dict(start=a,end=b,trained=model,counts=summary(cases),rows=cases)


def summary(cases):
    c={}
    for name,pick in [('all',cases),('first',[r for r in cases if r['fresh']==r['labels']]),
                      ('repeat',[r for r in cases if r['fresh']!=r['labels']])]:
        c[name]=dict(n=len(pick),**{k:sum(bool(set(r['five'][k])&set(r['labels'])) for r in pick) for k in MODES})
    for name in ['labels','fresh']:
        c[name]=dict(n=sum(len(r[name]) for r in cases),**{
                k:sum(len(set(r['five'][k])&set(r[name])) for r in cases) for k in MODES})
    return c


if __name__=='__main__':
    h=read('reading-plan')['cuts']
    trials=[]
    for a,b in zip(h,h[1:]):
        r=replay(a,b)
        print(a[:7],r['counts']['all'],r['counts']['fresh'],flush=True)
        trials.append(r)
    totals=summary([v for r in trials for v in r['rows']])
    print(totals)
    write('reading',dict(trials=trials,total=totals))
