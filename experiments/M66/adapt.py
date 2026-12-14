"""Replay a partially specialized encoder on two untouched ranges."""
from scan import vm,json,panels,HERE
from compare import fixed,prog,physical,sectors


def run():
    _,frozen = fixed()
    sample = json.loads((HERE/'frozen.json').read_text())['deficits']
    policy = sectors.specialize(sample)
    ranges = {'fresh':range(2**25+642,2**25+705,2),'large':range(2**27-64,2**27,2)}
    data = {}
    for key,ns in ranges.items():
        source = panels.Source(ns[-1])
        for world in ['real','right']:
            rows = []
            for n in ns:
                v = vm.execute(prog(n,world,policy),panels=source)
                assert v['queries']==[1]
                actual = sectors.flags(source.rows(n),[59,89,127,211],world)
                assert physical(actual,v['mask'])==v['merged']
                old = sectors.binary(v['sectors'],frozen)
                assert not old['queries'] and old['ceiling']==v['ceiling']
                rows.append([n,v['mask'],v['value'],v['ceiling'],old['loss'],v['loss'],v['deficits']])
            data[key+'-'+world] = dict(rows=rows,queries=v['queries'],
                exact=sum(r[5]==0 for r in rows),loss=sum(r[5] for r in rows),
                frozen_exact=sum(r[4]==0 for r in rows),frozen_loss=sum(r[4] for r in rows),
                ceiling=sum(r[3] for r in rows),value=sum(r[2] for r in rows))
        del source
    return dict(policy=policy,data=data)


if __name__=='__main__':
    print(vm.encode(run()))
