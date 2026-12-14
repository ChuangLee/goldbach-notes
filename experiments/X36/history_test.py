"""Earlier snapshot contact, three separate information sets."""
from collections import Counter,defaultdict
from math import fsum
from pathlib import Path

from snap import address,briefing,charge,emit,read,role_cases,snap,survey_history,terms


def packets(idx,order,targets):
    # Prefix ranking with identical bodies in both arms. In one arm purchase
    # the whole responsive set atomically. In the other, pay only for the item.
    result={}
    for bound in (1200,4096):
        budget={}
        for closed in (False,True):
            used=3
            bought=set()
            for k in order:
                if k in bought:
                    continue
                add=briefing.closure([k],idx.links)-bought if closed else {k}
                costs=sum(len(terms.code(idx.row(t,'read')).encode())+1 for t in add)
                if used+costs-1<=bound:
                    used+=costs
                    bought.update(add)
                if bound-used<50:
                    break
            assert used-int(bool(bought))==charge([idx.row(t,'read') for t in sorted(bought)])<=bound
            complete={k for k in bought if briefing.closure([k],idx.links)<=bought}
            if closed:
                assert complete==bought
            hits=set(targets)&bought
            budget['closed' if closed else 'flat']=dict(cost=used-int(bool(bought)),visible=len(hits),
                complete=len(hits&complete),orphan=len(bought-complete),rows=len(bought))
        result[str(bound)]=budget
    return result


def temporal():
    weights=None
    last=None
    records=[]
    windows=[]
    info=Counter()
    for before,after in survey_history():
        age=address.arrival(Path(__file__).resolve().parents[2],before.rev)
        stats=Counter()
        start=len(records)
        for path,rows in sorted(after.groups.items()):
            if all(k in before.facts for k,r in rows):
                continue
            root=Path(path).stem.split('-')[0]
            idx=before.index(exclude=root)
            known={k:v for doc in before.groups.values() for k,v in doc if k in idx.facts}
            links=[(a,'inspired_by',b) for a,row in known.items() for b in row['refs'] if b in known]
            context=[]
            seen=[]
            learner=None
            for k,r in rows:
                past=[a for a in r['refs'] if a in known]
                y=[a for a in past if a not in seen]
                if k not in before.facts:
                    stats.update(new=1,labels=len(r['refs']),unavailable=len(r['refs'])-len(past),
                                 repeats=len(past)-len(y),first=len(y))
                if k not in before.facts and y:
                    if learner is None:
                        learner=address.Readers(known,links,age)
                    q=address.clean(r['claim'])
                    votes=learner.predict(q,context,seen)
                    if weights is None:
                        weights=address.uniform(votes)
                    if path!=last:
                        weights=address.restart(weights)
                        last=path
                    old=address.mix(votes,weights)
                    blind,predicted=briefing.route(idx,old,q)
                    supplied=sorted({a for a in after.facts[k]['sources'] if a in idx.actions})
                    given,_=briefing.route(idx,old,q,supplied)
                    assert not set(supplied)&set(y)
                    stats.update(queries=1,action=bool(supplied),action_first=len(y)*bool(supplied))
                    row=dict(id=k,old=before.rev[:9],new=after.rev[:9],target=y,inputs=supplied,predicted=predicted)
                    for name,p in [('text',old),('blind',blind),('given',given)]:
                        assert set(p)==set(known)-set(seen) and abs(fsum(p.values())-1)<1.e-11
                        v=address.measure(p,y)
                        v['budget']=packets(idx,address.ordered(p),y)
                        row[name]=v
                        stats[name]+=v['hits']
                    records.append(row)
                    # Feedback is strictly after all three predictions and costs.
                    weights=address.update(weights,votes,y)
                context.append(r['claim'])
                seen.extend(past)
        info.update(stats)
        windows.append([before.rev[:9],after.rev[:9],start,len(records),stats])
        print(windows[-1][:4],dict(stats),flush=True)
    report={}
    for source,segment in [('all',records),('supplied',[r for r in records if r['inputs']])]:
        modes={}
        for method in ('text','blind','given'):
            table=Counter()
            packet=defaultdict(Counter)
            change=[]
            for r in segment:
                y=set(r['target'])
                t=r[method]
                a=set(r['text']['top'])&y
                b=set(t['top'])&y
                table.update(first=len(y),rows=1,hits=len(b),gain=len(b-a),loss=len(a-b),bits=t['bits'])
                if a!=b:
                    change.append([r['id'],sorted(b-a),sorted(a-b)])
                for n,v in t['budget'].items():
                    for mode,z in v.items():
                        packet[n+'-'+mode].update(z)
            table['bits']=round(table['bits'],5)
            modes[method]=dict(totals=table,changed=change,budget=packet)
            print(source,method,dict(table),flush=True)
        report[source]=modes
    return dict(counts=info,windows=windows,records=records,report=report)


def mask():
    frozen=snap(read('plan')['base'])
    rows=[]
    counts=Counter()
    for k,t in sorted(frozen.tasks.items()):
        actions=sorted(set(t['uses'])&frozen.actions.keys())
        targets={x for x in t['uses'] if x in frozen.facts}
        if not actions or not targets:
            continue
        idx=frozen.index(omit=k)
        assert k not in idx.tasks
        shell,groups=idx.anchors(actions)
        declared=set().union(*(idx.direct[a] for a in actions))
        choices=set().union(*groups)
        probes={}
        for n in (1200,4096):
            p=idx.prepare(actions,n)
            visible={r[0] for r in p['body']}
            assert charge(p)<=n and briefing.closure(visible,idx.links)==visible
            probes[str(n)]=[charge(p),sorted(targets&visible)]
        counts.update(n=1,targets=len(targets),direct=len(declared&targets),all=len(choices&targets),
                      short=len(probes['1200'][1]),long=len(probes['4096'][1]))
        rows.append(dict(id=k,keys=actions,goals=sorted(targets),direct=sorted(declared&targets),
                         lost=sorted(targets-choices),budget=probes))
    print(counts,flush=True)
    return dict(counts=counts,rows=rows)


def run(suffix='-active'):
    emit('pilot',role_cases())
    emit('heldout'+suffix,mask())
    emit('temporal'+suffix,temporal())


if __name__=='__main__':
    run()
