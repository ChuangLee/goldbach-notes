"""Verify the compiled shortcut against full margins, then measure truth separately."""
import json
import sys
from search import HERE, numbers, panels, program, vm, PLAN
import price


def corpus():
    training = json.loads((HERE/'train.json').read_text())
    code = [program(numbers('discovery')[0],training['chosen'],w) for w in PLAN['controls']]
    code.extend([['case','X28-'+c],['filter',8],['couple'],['price']]
                for c in ('edge','chain','dense','m62'))
    return code


def compression():
    sample = corpus()
    result = vm.learn(sample,'cut8')
    for old,short in zip(sample,result['programs']):
        assert vm.execute(old)==vm.execute(short,result['defs'])
    novel = [['case','X28-next'],['call','cut8']]
    novel2 = program(numbers('test')[0],(1,211,211),'real')[:-3]+[['call','cut8']]
    for task in [novel,novel2]:
        assert vm.execute(task,result['defs'])==vm.execute(vm.expand(task,result['defs']))
    return dict(result,transfer=[vm.execute(p,result['defs'])['value'] for p in (novel,novel2)])


def run():
    ns = numbers('test')
    s = panels.Source(ns[-1])
    test = json.loads((HERE/'test.json').read_text())
    choice = test['selected']
    main = next(t for t in test['rows'] if t['choice']==choice)
    records = []
    k,a,b = choice
    assert k==1
    for i,n in enumerate(ns):
        raw = s.rows(n).group(k).mark(a,b)
        d = raw.reports()[0][1]
        reports = {}
        for world in PLAN['controls']:
            code = program(n,choice,world)
            result = vm.execute(code,panels=s)
            assert result['value']==vm.execute(code,panels=s,specialize=False)['value']
            assert result['value']==main['each'][world][i]
            row = raw.rotate(world)
            assert row.right.sum()==raw.right.sum()
            mask = row.key%2==1
            bad = int(row.right[mask].sum())
            if world!='global':
                assert bad==0 and int(row.left[row.key//2==1].sum())==0
            reports[world] = dict(pairs=int((row.left*row.right).sum()),bad_right=bad,
                                  cost=result['value'],moved=int((raw.right!=row.right).sum()))
            if world=='avoid':
                assert row.reports()==raw.reports()
                assert reports[world]['pairs']==result['value']
        cert = price.solve(d)
        independent = price.verify(d,cert)
        assert int(independent['value'])==reports['real']['cost']
        records.append(dict(N=n,problem=d,world=reports))
    return dict(choice=choice,minimum=min(min(sum(r['problem']['m'],[])) for r in records),
                aggregate={w:{k:sum(r['world'][w][k] for r in records)
                           for k in records[0]['world'][w]} for w in PLAN['controls']},
                records=records)


if __name__=='__main__':
    print(vm.encode(dict(learn=compression,examples=corpus,audit=run)[sys.argv[1]]()))
