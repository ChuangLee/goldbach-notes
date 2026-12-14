"""Compare live role visibility to a frozen run without the forward procedure stream."""
from contextlib import closing
from sample import HERE,json,sys,write
import pulse,memory,atlas
from research import portfolio


def scan():
    totals=dict(tasks=0,direct=0,ranked=0,complete=0,measured=0,measured_complete=0)
    samples={}
    with closing(atlas.connect()) as db:
        for task in portfolio():
            h,order,keys=pulse.layout(db,task,'forward')
            procs={k for k in keys if k.startswith('proc:')}
            if not procs:
                continue
            frame=pulse.frame(db,task,'forward')
            pulse.verify(frame)
            stored=set(frame['cards'])
            assert memory.size(frame)<=4096
            ids=memory.state(db,task)['header']['observations']
            g=memory.request(h,order,keys,ids)['groups']
            missing=sorted({k for tag in ('core','move','read','tool') for k in g[tag]}-stored)
            counts=dict(direct=len(procs),ranked=len(procs.intersection(order)),
                        bytes=memory.size(frame),missing=missing,unranked=sorted(procs-set(order)))
            samples[task]=counts
            totals['tasks']+=1
            totals['direct']+=len(procs)
            totals['ranked']+=counts['ranked']
            totals['complete']+=not missing
            if ids:
                totals['measured']+=1
                totals['measured_complete']+=not missing
    return dict(totals=totals,frames=samples)


if __name__=='__main__':
    doc=scan()
    print(doc['totals'],doc['frames']['hit-product'])
    if '--write' in sys.argv:
        write('after.json' if doc['frames']['hit-product']['ranked']==9 else 'before.json',doc)
    else:
        assert doc['totals']['ranked']==doc['totals']['direct']
        assert doc['totals']['measured']==doc['totals']['measured_complete']
