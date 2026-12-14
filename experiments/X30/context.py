"""Live audit. Compare one restricted view to the same view with opt-in growth."""
from contextlib import closing
from trial import vm
import atlas
import memory
import pulse


def run(db):
    results=[]
    for name in ('joint-periods','chain-support'):
        state=memory.state(db,name)
        h=state['header']
        must=set(h['controls']['ids']+h['observations'])
        for role in ('lead',*pulse.ROLES):
            small=pulse.frame(db,name,role,3072)
            full=pulse.complete_frame(db,name,role,3072,4096)
            pulse.verify(full)
            assert must<=full['cards'].keys()
            assert memory.size(full)<=full['header']['limit']<=4096
            grew=small!=full
            assert grew==bool(must-small['cards'].keys())
            if grew:
                assert pulse.apply(small,pulse.delta(small,full))==full
            results.append([name,role,grew,memory.size(full)])
    return dict(rows=results,expanded=sum(r[2] for r in results),complete=len(results))


if __name__=='__main__':
    with closing(atlas.connect()) as db:
        print(pulse.encode(run(db)))
