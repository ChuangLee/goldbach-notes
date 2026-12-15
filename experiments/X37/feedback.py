"""Preserve the actual costs, correction rule and exposure score from X36.

Each slot is one primary class. Giving it one unused alternative of the
same role and no greater price keeps the selected page valid after a swap.
The candidates and counterexamples here are deliberately chosen in hindsight.
"""
from collections import Counter,defaultdict
import sys
from replace import HERE,emit,exchange,read,terms

sys.path.insert(0,str(HERE.parent/'X36'))
from snap import snap
import briefing
import pages


def experiment(book,probe,goals):
    anchor=set(book.groups)
    def score(seen):
        return (Counter(book.rows[k][1] for k in seen),
                sorted(seen&goals) if goals is not None else len(anchor&seen))
    old=book.page(4096)
    seen=book.validate(old)
    assert [len(old.encode()),4096,len(seen)]==probe['steps'][0]
    assert (len(goals&seen) if goals is not None else len(anchor&seen))==probe['after']
    def target(k):
        row=book.rows[k]
        return row[3] in ('rejected','boundary') if k.startswith('fact:') else row[2]=='x'
    def role(k):
        return book.rows[k][1]
    # Do not charge the removal of a row already needed by another row.
    known=goals or set()
    must={v for k in seen for _,v in book.rows[k][-1]}
    bad={k for k in seen if target(k)}
    eligible=(bad&anchor)-known-must
    supply=defaultdict(list)
    for k in sorted(anchor-seen-known):
        if not target(k) and book.groups[k]-{k}<=seen-eligible:
            supply[role(k)].append(k)
    # Greedily pair two sorted price lists, so a donor is never used twice.
    price=lambda k:(book.prices[k],k)
    for row in supply.values():
        row.sort(key=price,reverse=True)
    cells=[]
    for k in sorted(seen,key=price):
        cells.append([k,k,[role(k)],1,1,int(k in bad)])
        if k in eligible:
            pool=supply[role(k)]
            if pool and book.prices[pool[-1]]<=book.prices[k]:
                cells.append([pool.pop(),k,[role(k)],1,0,0])
    # Saturated primary classes retain their old labels. A non-saturated
    # slot admits exactly one other literal row. Its role is also a channel.
    c=exchange.solve(cells,{'method':'words'})
    assert c['status']=='attained'
    edits=c['edits']
    now=set(seen).symmetric_difference(edits)
    new=book.prefix(set())+''.join(book.render[k] for k in book.order if k in now)
    assert book.validate(new)==now and score(seen)==score(now)
    assert len(new.encode())<=len(old.encode())<=4096
    lost=bad-now
    out=dict(before=len(bad),after=c['after'],eligible=len(eligible),lost=len(lost))
    if lost:
        assert c['after']==sum(map(target,now))
        out['witness']=dict(use=probe['use'],id=probe.get('id'),original=sorted(seen),
                            lose=sorted(lost),add=sorted(now-seen),score=score(now),
                            cost=[len(s.encode()) for s in [old,new]],keys=terms.digest(cells))
    return out


def run():
    plan=read('feedback-plan')
    data=snap(plan['base'])
    index=data.index()
    hidden={r['id']:set(r['goals']) for r in read('../X36/heldout-active')['rows']}
    outputs={}
    for arm,bench in read('../X36/packing-active')['budgets']['4096']['tests'].items():
        stats=Counter()
        examples=[]
        for item in bench:
            case=item.get('id')
            idx=data.index(omit=case) if case else index
            book=pages.Book(idx,item['use'],cascade=False)
            trial=experiment(book,item,hidden.get(case))
            if 'witness' in trial:
                examples.append(trial.pop('witness'))
            stats.update(trial)
            stats.update(cases=1,changed=int(trial['lost']>0),hits=item['after'])
        outputs[arm]=dict(stats=stats,witnesses=examples)
        print(arm,dict(stats),flush=True)
    emit('feedback',outputs)


if __name__=='__main__':
    run()
