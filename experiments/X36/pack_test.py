"""Endpoint, closure, and byte coverage. All earlier reference bytes count."""
from collections import Counter,defaultdict
from itertools import combinations
from snap import briefing,charge,emit,read,snap,terms
import cue
import pages


def allsub(v):
    for size in range(len(v)+1):
        for combo in combinations(sorted(v),size):
            yield frozenset(combo)


def locate(table,need):
    hit={k for k,(keys,_) in table.items() if need<=keys}
    if not hit:
        return frozenset(),None,None
    base=next(iter(hit))
    common=set(table[base][1])
    union=set()
    for k in hit:
        common.intersection_update(table[k][1])
        union.update(table[k][1])
    return frozenset(hit),frozenset(common),frozenset(union)


def census(idx):
    rows=idx.task_rows
    active=set().union(*(a for a,y in rows.values()))
    observed={x for a,y in rows.values() for x in allsub(a)}
    lookup={x:locate(rows,x) for x in observed}
    counts=Counter()
    examples={}
    full=[]
    for need in sorted(observed,key=lambda x:(len(x),sorted(x))):
        match,common,union=lookup[need]
        c=cue.compile_table(rows,need)
        assert set(c['match'])==match and set(c['all'])==common and set(c['some'])==union-common
        sizes={}
        for col,test in (('identify',(0,)),('retain',(1,)),('answers',(1,2))):
            xs={frozenset(key) for key,witness in c[col]}
            # All qualifying subsets must themselves occur at least once.
            def good(s):
                return all(lookup[s][j]==lookup[need][j] for j in test)
            brute={s for s in allsub(need) if good(s) and all(not good(s-{k}) for k in s)}
            assert xs==brute
            for key,witness in c[col]:
                assert set(witness)==set(key)
                for a,w in witness.items():
                    back=lookup[frozenset(key)-{a}][0]-match
                    assert w in back
                    if col=='retain':
                        assert not common<=rows[w][1]
                    if col=='answers':
                        assert not common<=rows[w][1]<=union
            sizes[col]=min(map(len,xs))
        assert sizes['retain']<=sizes['answers']<=sizes['identify']<=len(need)
        if need:
            counts.update(inputs=1,before=len(need),**sizes)
            if common:
                counts.update(with_common=1,observations=len(need),retain_common=sizes['retain'])
            for tag in ('retain','answers'):
                if sizes[tag]<sizes['identify'] and common:
                    counts[tag+'_smaller']+=1
                    examples.setdefault(tag,c)
        if any(need==v and need for v,w in rows.values()):
            full.append([sorted(need),sizes,len(match),len(common)])
    for a,b in combinations(sorted(active),2):
        if frozenset([a,b]) in observed:
            continue
        c=cue.compile_table(rows,[a,b])
        assert c['match']==[] and len(c['conflict'])==1 and c['conflict'][0][0]==[a,b]
        assert sorted(x for x,_ in c['restore'])==[[a],[b]]
        for drop,ids in c['restore']:
            assert lookup[frozenset({a,b}-set(drop))][0]==set(ids)
        counts['no_pair']+=1
        examples.setdefault('conflict',c)
    return dict(counts=counts,actions=len(active),examples=examples,full=full)


def earlier(index,acts,goal,limit,walk,*,cascade=False):
    plain=index.prepare(acts,limit)
    assert charge(plain)<=limit
    before={r[0] for r in plain['body']}
    assert briefing.closure(before,index.links)==before
    b=pages.Book(index,acts,cascade=cascade)
    if goal is None:
        goal=set(b.groups)
    seen=set()
    doc=None
    steps=[]
    first=None
    while True:
        budget=max(limit,b.minimum(seen))
        if not walk and budget>limit:
            first=set()
            steps.append([0,budget,0])
            break
        doc=b.page(budget,doc)
        decoded=pages.unpack(doc)
        now={r[0] for r in decoded['body']}
        assert len(doc.encode())<=budget
        assert seen.isdisjoint(now)
        for r in decoded['body']:
            assert terms.code(b.rows[r[0]])==terms.code(r)
        assert briefing.closure(now,index.links)<=seen|now
        seen.update(now)
        assert decoded['remaining']==len(b.groups.keys()-seen)
        if first is None:
            first=now if budget<=limit else set()
        steps.append([len(doc.encode()),budget,len(now)])
        if not walk or not decoded['remaining']:
            break
        assert now
    if walk:
        assert seen==b.rows.keys()
    old,new=goal&before,goal&first
    return dict(use=acts,goal=len(goal),eligible=len(goal&b.groups.keys()),
                rows=len(b.rows),bytes=charge(plain),before=len(old),after=len(new),
                gains=sorted(new-old),losses=sorted(old-new),steps=steps)


def aggregate(cases):
    c=Counter()
    for r in cases:
        c.update(cases=1,goal=r['goal'],eligible=r['eligible'],before=r['before'],after=r['after'],
                 gain=len(r['gains']),loss=len(r['losses']),bytes_old=r['bytes'],bytes_new=r['steps'][0][0],
                 pages=len(r['steps']),rows=r['rows'])
    return c


def run(suffix='-active'):
    data=snap(read('plan')['base'])
    idx=data.index()
    pilot=read('pilot')
    old=snap(pilot['revision']).index()
    actions=pilot['packet']['use']
    p=earlier(old,actions,set(pilot['goal']),4096,True)
    assert p['before']==len(pilot['visible'])
    print('pilot',p,flush=True)
    out={}
    for size in (1200,4096):
        def price(i,a,t=None):
            return earlier(i,sorted(a),t,size,size==4096)
        tests=dict(single=[price(idx,[k]) for k in sorted(idx.actions)],
                   tasks=[price(idx,v) for k,(v,w) in sorted(idx.task_rows.items()) if v])
        missing=[]
        prior=read('heldout'+suffix)['rows']
        for case in prior:
            row=price(data.index(omit=case['id']),case['keys'],set(case['goals']))
            control=case['budget'][str(size)]
            assert [row['bytes'],row['before']]==[control[0],len(control[1])]
            missing.append(dict(row,id=case['id']))
        tests['heldout']=missing
        stats={}
        for name,rows in tests.items():
            stats[name]=aggregate(rows)
            stats[name]['oversize']=sum(b>size for r in rows for c,b,n in r['steps'])
            print(size,name,dict(stats[name]),flush=True)
        out[str(size)]=dict(stats=stats,tests=tests)
    emit('packing'+suffix,dict(pilot=p,budgets=out))
    c=census(idx)
    print(c['counts'])
    emit('cues',c)


if __name__=='__main__':
    run()
