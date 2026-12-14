"""Require prefix closure while reducing the largest page."""
from collections import Counter
from snap import emit,read,snap
from pack_test import earlier


def run():
    data=snap(read('plan')['base'])
    index=data.index()
    hidden={v['id']:set(v['goals']) for v in read('heldout-active')['rows']}
    stats={}
    changed=[]
    for kind,tests in read('packing-active')['budgets']['4096']['tests'].items():
        c=Counter()
        for before in tests:
            k=before.get('id')
            idx=data.index(omit=k) if k else index
            r=earlier(idx,before['use'],hidden.get(k),4096,True,cascade=True)
            for key in ('use','rows','goal','eligible','before','after','losses','gains'):
                assert r[key]==before[key]
            old=before['steps']
            new=r['steps']
            c.update(tests=1,big=sum(t[1]>4096 for t in old),
                     still_big=sum(t[1]>4096 for t in new),
                     bytes_old=sum(t[0] for t in old),bytes_new=sum(t[0] for t in new),
                     steps_old=len(old),steps_new=len(new),rows=r['rows'])
            if old!=new:
                changed.append([kind,k,before['use'],old,new])
        print(kind,c)
        stats[kind]=c
    emit('cascade',dict(stats=stats,changed=changed))


if __name__=='__main__':
    run()
