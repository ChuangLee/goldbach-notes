"""Collect physical queries first. Open full grids only afterwards."""
from learn import record, evaluate, dataset
from periods import (BATCHES, ORDER, AXES, MODEL, POLICY, CODE, SPEC, Sample,
                     Queries, independent, f, np, HERE, digest)


def counts(a):
    return [a.count(i) for i in range(3)]


def probe(samples, method, rollup=True):
    children = [Queries(s,rollup) for s in samples]
    if method == 'scan':
        answer = []
        for i in range(len(ORDER.points)):
            low = 2
            for q in children:
                low = min(low,q(i))
                if not low:
                    break
            answer.append(low)
        probes, tape, trace = len(answer), None, None
    else:
        ask = children[0] if len(children)==1 else f.Minimum(ORDER,children)
        obs = f.Memory(ORDER)
        answer = obs.solve(ask,method)
        probes, tape, trace = len(obs.trace), ''.join(obs.tape), obs.trace
    cost = dict(probes=probes, leaves=sum(q.calls for q in children), visits=sum(q.visits for q in children),
                histograms=sum(len(q.cache) for q in children), bits=len(tape) if tape is not None else None)
    return answer, cost, tape, trace


def stats(samples):
    field, cost, tape, trace = probe(samples,POLICY)
    audit = {}
    for name in ['scan','bottom','top','balance']:
        other, met, _, _ = probe(samples,name)
        if other != field:
            raise ArithmeticError('policy mismatch')
        audit[name] = met
    # Compare identical policies on the raw histogram route too.
    for name in ['scan',POLICY]:
        other, met, _, _ = probe(samples,name,False)
        assert other == field
        audit['raw_'+name] = met
    border = ORDER.border(field,2)
    assert set(border) <= {i for i,y in trace}
    assert f.decode(ORDER,tape,POLICY) == field
    return field, dict(n=[s.n for s in samples], mandatory=len(border), counts=counts(field),
                       selected=cost, tape=tape, baselines=audit)


def witness_pair(field, wrong):
    # A comparable pair defeats the specific proposed inference rule.
    for i,(k,g,d) in enumerate(ORDER.points):
        for j,(l,h,e) in enumerate(ORDER.points):
            if k!=l or d!=e or g>=h:
                continue
            if wrong == 'numeric' and field[i]>field[j]:
                return [[list(ORDER.points[t]),field[t]] for t in (i,j)]
            if wrong == 'bit' and h%g==0 and field[i]==1 and field[j]==2:
                return [[list(ORDER.points[t]),field[t]] for t in (i,j)]


def totals(rows):
    def cost(fn):
        return {key:sum(fn(r)[key] for r in rows) for key,v in fn(rows[0]).items() if v is not None}
    return dict(mandatory=sum(r['mandatory'] for r in rows),
                counts=[sum(r['counts'][j] for r in rows) for j in range(3)],
                selected=cost(lambda r:r['selected']),
                baselines={k:cost(lambda r:r['baselines'][k]) for k in rows[0]['baselines']})


def trial():
    data = dict(policy=POLICY,axes=AXES,model=digest(HERE/'model.json'),
                held=evaluate(dataset('M64-132272'), CODE))
    for control in (False,True):
        singles, batches, fail, witnesses = [], [], {}, []
        for batch in BATCHES:
            samples = [Sample(n,control) for n in batch]
            joint, report = stats(samples)
            batches.append(report)
            children = []
            for sample in samples:
                field, results = stats([sample])
                children.append(field)
                singles.append(dict(**results, audit=sample.stats))
                # The audit cannot change the policy, the response code, or the tape.
                witness = None
                for i,point in enumerate(ORDER.points):
                    value, _, proof = independent(sample,point)
                    if value != field[i]:
                        raise ValueError((sample.n,point,value,field[i]))
                    if proof and not witness:
                        witness = proof
                if witness:
                    witnesses.append(witness)
                for kind in ('numeric','bit'):
                    if kind not in fail and (pair := witness_pair(field,kind)):
                        fail[kind] = dict(n=sample.n,pair=pair)
                print('control' if control else 'real',sample.n,counts(field),
                      results['selected']['leaves'],results['mandatory'],flush=True)
            assert joint == list(map(min,zip(*children)))
        tag = 'shift' if control else 'real'
        data[tag] = dict(singles=singles,batches=batches,each=totals(singles),weakest=totals(batches),
                         failures=fail,witnesses=witnesses)
        print(tag,data[tag]['each'],data[tag]['weakest'],flush=True)
    record('trial',data)
    first = data['real']['singles'][0]
    record('example',dict(policy=POLICY,axes=AXES,tape=first['tape'],n=first['n'][0]))


if __name__ == '__main__':
    trial()
