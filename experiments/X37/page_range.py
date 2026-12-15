"""Exact ranges on the published visible counts, not a new pagination policy."""
from itertools import combinations,product

from feedback import Counter,briefing,emit,pages,read,snap


def adverse(row):
    return row[3] in ('rejected','boundary') if row[0].startswith('fact:') else row[2]=='x'


def families(groups):
    # Any closed set is the union of the principal closures of its own members.
    # Components are disjoint, so bytes, roles and both adverse counts add.
    for block,ids in briefing.components(groups):
        pool={frozenset()}
        for k in sorted(ids):
            pool.update([s|groups[k] for s in pool])
        yield block,sorted(pool,key=lambda s:sorted(s))


def opt(book,seen,goal,anchors=False):
    levels=(*briefing.LEVELS,'link')
    bad={k for k in book.rows if adverse(book.rows[k])}
    def state(keys):
        c=Counter(book.rows[k][1] for k in keys)
        return tuple(c[r] for r in levels)+(len(bad&keys),len(bad&keys&seen))
    desired=state(seen)[:-2]
    head=book.prefix(set())
    start=len(head.encode())
    prices=book.prices
    def offer(best,s,c,keys):
        if c<=4096 and (s not in best or c<best[s][0]):
            best[s]=c,keys
    d={(0,)*(len(desired)+2):(start,frozenset())}
    groups=book.groups if anchors else {k:briefing.closure([k],book.links) for k in book.order}
    for block,pool in families(groups):
        required=goal&block&seen
        local={}
        for u in pool:
            if u&goal==required:
                offer(local,state(u),sum(prices[k] for k in u),u)
        new={}
        for a,(c,v) in d.items():
            for b,(p,w) in local.items():
                if c+p<=4096 and all(x+y<=z for x,y,z in zip(a,b,desired)):
                    offer(new,tuple(x+y for x,y in zip(a,b)),c+p,v|w)
        d=new
    return {s[-2:]:(c,u) for s,(c,u) in d.items() if s[:-2]==desired}


def experiment(book,probe,goal):
    old=book.page(4096)
    seen=book.validate(old)
    before=len(old.encode())
    n=sum(adverse(book.rows[k]) for k in seen)
    assert len(seen)==probe['steps'][0][2]
    if len(book.rows)>len(seen) and n:
        options=opt(book,seen,goal)
    else:
        options={(n,n):(before,seen)}
    assert options[n,n][0]<=before
    def test(options,budget):
        keep,overlap,c,new=min((i,j,c,s) for (i,j),(c,s) in options.items() if c<=budget)
        least=min(j for (i,j),(p,s) in options.items() if p<=budget)
        delta=n-keep
        ans=dict(loss=delta,swappable=n-least,affected=int(delta>0))
        if not delta:
            return ans,None
        doc=book.prefix(set())+''.join(book.render[k] for k in book.order if k in new)
        assert book.validate(doc)==new and len(doc.encode())==c
        assert seen&goal==new&goal
        assert Counter(book.rows[k][1] for k in seen)==Counter(book.rows[k][1] for k in new)
        assert sum(adverse(book.rows[k]) for k in new)==keep
        return ans,dict(use=probe['use'],id=probe.get('id'),original=sorted(seen),remove=sorted(seen-new),
                        add=sorted(new-seen),cost=[before,c],bad=[n,keep],lost=n-overlap)
    row=dict(anchors=len(book.groups),before=n,hits=probe['after'])
    row['old'],_=test(options,before)
    row['budget'],example=test(options,4096)
    if example:
        # Can a replacement still be obtained by choosing just original anchors?
        from_groups=opt(book,seen,goal,True)
        if from_groups:
            example['anchors'],_=test(from_groups,4096)
    return row,example


def tiny():
    # Brute check the full closed-set family against all directed graphs on
    # three labels, including cycles and redundant edges.
    ids='abc'
    edges=[(a,b) for a in ids for b in ids if a!=b]
    for word in product([0,1],repeat=len(edges)):
        links={a:[('r',v) for (t,v),b in zip(edges,word) if a==t and b] for a in ids}
        groups={k:briefing.closure([k],links) for k in ids}
        generated={frozenset().union(*g) for g in product(*(p for b,p in families(groups)))}
        brute={frozenset(keys) for n in range(4) for keys in combinations(ids,n)
               if briefing.closure(keys,links)==set(keys)}
        assert generated==brute


def run():
    tiny()
    plan=read('feedback-plan')
    data=snap(plan['base'])
    idx=data.index()
    hidden={r['id']:set(r['goals']) for r in read('../X36/heldout-active')['rows']}
    out={}
    for name,tests in read('../X36/packing-active')['budgets']['4096']['tests'].items():
        stats=Counter()
        results=[]
        examples=[]
        for item in tests:
            case=item.get('id')
            book=pages.Book(data.index(omit=case) if case else idx,item['use'],cascade=False)
            row,example=experiment(book,item,hidden.get(case,set()))
            results.append(row)
            if example:
                examples.append(example)
                stats.update(anchor_loss=example.get('anchors',{}).get('loss',0))
            stats.update(cases=1,before=row['before'],hits=row['hits'])
            for k in ('old','budget'):
                stats.update({k+'_'+r:v for r,v in row[k].items()})
        out[name]=dict(stats=stats,witnesses=examples,details=results)
        print(name,dict(stats),flush=True)
    emit('page-range',out)


if __name__=='__main__':
    run()
