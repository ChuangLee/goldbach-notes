"""Allocate branch checks over five occupancy ranges and transfer M09 errors."""
import json
import sys
from collections import Counter

from learn import HERE,cover,legacy,shared,records,train
from trials import history_pool,queries,score

EDGES = (2,8,128,2048)


def group(count):
    return sum(count>k for k in EDGES)


def calibrate(data):
    t = train(data,22)
    candidates=cover(history_pool(data,22),100)
    table=[Counter() for _ in range(5)]
    for i,d,c,_ in queries(t,data,22,24):
        if d:
            k=next((j+1 for j,q in enumerate(candidates) if d>>q&1),len(candidates)+1)
            table[group(t.freq[i])][k]+=c
    return [max(row,default=0) for row in table],len(candidates)


def policy(tree, choices, group_ids):
    return [[j for j in choices[g] if not tree.used[i]>>j&1] for i,g in enumerate(group_ids)]


def fit(data):
    budgets,limit=calibrate(data)
    t=train(data)
    pool=history_pool(data,24)
    order=cover(pool,100)
    # On the smallest buckets, add probes from M09's missed columns and
    # all pairwise XORs, weighted by the number of times each pair occurred.
    prior=legacy()
    mix=prior.copy()
    for d,w in prior.items():
        for u,c in prior.items():
            if d<u:
                mix[d^u]+=w*c
    bonus=cover(mix,100)
    chosen=[]
    for j,k in enumerate(budgets):
        p=order[:k+len(order)-limit]
        if j<=2:
            p=list(dict.fromkeys(p+bonus))
        chosen.append(p)
    ids=list(map(int,map(group,t.freq)))
    plans={'none':shared(t,[]),'global':shared(t,order),
           'age':policy(t,[order[:k+len(order)-limit] for k in budgets],ids),
           'mix':policy(t,chosen,ids)}
    obj=t.export()
    obj.update(probes=chosen,buckets=ids)
    (HERE/'machine.json').write_text(json.dumps(obj,separators=(',',':'))+'\n')
    return t,plans,dict(calibration=budgets,old_width=limit,base=order,extra=bonus,
                        bands=EDGES,widths=list(map(len,chosen)))


if __name__=='__main__':
    m,plans,spec=fit(records(sys.argv[1]))
    far=records(sys.argv[2])
    report=dict(train=len(m.words),policy=spec)
    all_errors=Counter()
    for start,end in ((24,27),(27,28)):
        seq=queries(m,far,start,end)
        band={}
        for k,p in plans.items():
            r,errors=score(m,seq,p,True)
            band[k]=r
            if k=='mix':
                all_errors.update(errors)
        report[f'{start}-{end}']=band
    (HERE/'panel-test.json').write_text(json.dumps(report,indent=2)+'\n')
    (HERE/'miss.json').write_text(json.dumps([[hex(w),c] for w,c in all_errors.most_common()])+'\n')
    print(report)
