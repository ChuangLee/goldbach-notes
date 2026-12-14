"""Learn from the failed scale. Recheck on two untouched blocks."""
from scan import vm,json,panels,HERE
from compare import fixed,prog,sectors,physical
from freeze import BOUNDS


def revise():
    previous,_ = fixed()
    train = json.loads((HERE/'frozen.json').read_text())['deficits']
    history = json.loads((HERE/'adapt.json').read_text())
    scale = history['data']['large-real']['rows']
    mask = sectors.specialize(train+[v[-1] for v in scale])
    ranges = [range(2**26+2,2**26+65,2),range(2**27-128,2**27-65,2)]
    data = {}
    for ns in ranges:
        assert set(ns).isdisjoint({v[0] for v in scale}) and min(ns)>previous[-1]
        source = panels.Source(ns[-1])
        for world in ['real','right']:
            rows = []
            for n in ns:
                v = vm.execute(prog(n,world,mask),panels=source)
                assert v['queries']==[1,2]
                actual = sectors.flags(source.rows(n),BOUNDS,world)
                assert v['merged']==physical(actual,v['mask'])
                assert (actual.right[actual.key%2==1]==0).all()
                old = sectors.binary(v['sectors'],history['policy'])
                assert old['ceiling']==v['ceiling']
                rows.append([n,v['mask'],v['value'],v['ceiling'],old['loss'],v['loss']])
            data[str(ns[0])+'-'+world] = dict(rows=rows,
                exact=sum(r[-1]==0 for r in rows),before=sum(r[-2]==0 for r in rows),
                loss=sum(r[-1] for r in rows),old_loss=sum(r[-2] for r in rows))
        del source
    return dict(policy=mask,data=data)


if __name__=='__main__':
    print(vm.encode(revise()))
