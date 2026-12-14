"""Apply the same action selector to the price worlds and to reader traces."""
from collections import Counter
from functools import reduce
from operator import and_
from envelope import load,read,emit,accepted,ORDERS
import options


def specs(is_low,word_count,count):
    return [is_low,word_count==15,word_count>=14,count>=20,count>=21,count>=22]


def compress(records):
    seen=set()
    rows=[]
    for u,d,j,mask in records:
        x=specs(j==0,u.bit_count(),u.bit_count()+d.bit_count())
        k=tuple(x),mask
        if k not in seen:
            rows.append([f'{u}/{d}/{j}',x,accepted(mask)])
            seen.add(k)
    return dict(keys=['low','words15','words14plus','sites20','sites21','sites22'],rows=rows)


def on_period():
    for result in read('period')['results']:
        cases=result['cases']
        for g in result['classes']:
            for i,j in g['rows']:
                yield *cases[i][:2],j,int(g['mask'],16)


def research():
    # Honest impossibility stress. Which current ranking choices preserve the
    # highest number of first hits? Features are read before scoring.
    rows=[]
    found=Counter()
    for r in read('temporal-active')['records']:
        t,a,b=[r[k] for k in ('text','given','blind')]
        features=[bool(r['inputs']),a['top']!=t['top'],b['top']!=t['top'],
                  bool(set(r['predicted'])&set(r['inputs']))]
        scores={k:r[k]['hits'] for k in ('text','given','blind')}
        best=max(scores.values())
        found.update(scores,oracle=best)
        choices=sorted(k for k,z in scores.items() if z==best)
        rows.append([r['id'],features,choices])
    data=dict(keys=['supplied','given differs','blind differs','one guessed'],rows=rows)
    trial=options.solve(data)
    return dict(inputs=data,totals=found,result=trial)


def run():
    cases,entries=load()
    narrow=compress(on_period())
    wide=compress((u,d,j,v) for (u,d,m),row in zip(cases,entries) for j,v in enumerate(row))
    visible=dict(allow=narrow['keys'][1:])
    by_layout=options.solve(narrow,visible)
    by_prior=options.solve(wide)
    assert [r['read'] for r in by_prior['rules']]==[['low']]
    # Show the result even granting every fact about the layout.
    bad=[]
    total=0
    for (u,d,m),row in zip(cases,entries):
        if reduce(and_,row)==0:
            bad.append([u,d,m])
            total+=m
    u,d,m=bad[0]
    row=entries[cases.index((u,d,m))]
    impossible=dict(keys=['mask','duplicates'],
                    rows=[[str(j),[u,d],accepted(v)] for j,v in enumerate(row)])
    refusal=options.solve(impossible)
    assert refusal['conflict']
    # Execute the chosen priority, not just its abstract decision count.
    chosen=[options.lookup(by_prior,dict(low=(i==0)))[0][1][0] for i in range(3)]
    assert all(v>>ORDERS.index(chosen[i])&1 for row in entries for i,v in enumerate(row))
    scores=research()
    print('physical',len(narrow['rows']),[r['read'] for r in by_layout['rules']])
    print('general',len(wide['rows']),chosen,len(bad),total,refusal)
    print('readers',scores['totals'],str(scores['result'])[:230])
    emit('decision-input',dict(period=narrow,envelope=wide,layout=impossible,readers=scores.pop('inputs')))
    emit('decision',dict(period=by_layout,envelope=by_prior,choice=chosen,
                         layout=refusal,all_conflicts=bad,uncertain=total,readers=scores))


if __name__=='__main__':
    run()
