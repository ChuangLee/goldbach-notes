"""Look one explicit step past the last page, without affecting any earlier choice."""
from collections import Counter
from snap import read,snap,emit
import briefing
import pages


def walk(b,doc=None,seen=None):
    have=set() if seen is None else set(seen)
    events=[]
    while True:
        doc=b.page(4096,doc)
        page=pages.unpack(doc)
        extra={row[0] for row in page['body']}
        assert have.isdisjoint(extra) and len(doc.encode())<=4096
        have.update(extra)
        assert briefing.closure(have,b.links)==have
        events.append([len(doc.encode()),len(extra)])
        if not page['remaining']:
            break
        assert extra
    assert have==b.rows.keys()
    return doc,events,have


def run():
    db=snap(read('plan')['base'])
    rows=[]
    stats=Counter()
    for r in read('heldout-active')['rows']:
        index=db.index(omit=r['id'])
        keys=r['keys']
        direct=pages.Book(index,keys)
        rest=pages.Book(index,keys,adjacent=True)
        doc,old,before=walk(direct)
        _,added,after=walk(rest,doc,before)
        goals=set(r['goals'])
        lost=goals-before
        proof=index.adjacent(before)
        assert lost<=proof.keys() and set(proof)==rest.groups.keys()
        stats.update(tasks=1,goals=len(goals),seeds=len(goals&direct.groups.keys()),
                     reached=len(goals&before),expanded=len(goals&after),first_facts=len(before&index.facts.keys()),
                     more_facts=len(set(proof)),expanded_facts=len(after&index.facts.keys()),
                     old_pages=len(old),extra_pages=len(added),old_bytes=sum(c for c,_ in old),
                     extra_bytes=sum(c for c,_ in added))
        rows.append(dict(id=r['id'],old=old,extra=added,added={k:proof[k] for k in sorted(lost)}))
    print(stats)
    emit('adjacent',dict(stats=stats,rows=rows))


if __name__=='__main__':
    run()
