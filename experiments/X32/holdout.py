"""Fresh inputs. No access to training labels. Three-way check of each answer."""
from learn import record, read, HERE, digest
from periods import ORDER, AXES, Sample, independent, f
from trial import probe, counts
import zlib

PLAN = read(HERE/'repair-plan.json')
FROZEN = read(HERE/'static.json')
if digest(HERE/'static.json') != '9a22ae16983a03fa8f7090f5a8e6f539d6d2a4589292f4a9fa84b3c8f42b0a22' or \
        FROZEN['plan'] != digest(HERE/'repair-plan.json'):
    raise ValueError('unfrozen test plan or scheduler')
NEW = FROZEN['policy']
GROUPS = [[b+t for t in PLAN['holdout_offsets']] for b in PLAN['holdout_bases']]


def run(samples):
    y, price, tape, trace = probe(samples,NEW)
    assert y == f.decode(ORDER,tape,NEW)
    costs = dict(static=price)
    for method in ('scan','balance','product'):
        z, cost, _, _ = probe(samples,method)
        assert y == z
        costs[method] = cost
    must = ORDER.border(y,2)
    assert set(must) <= {i for i,v in trace}
    return y, dict(n=[s.n for s in samples],counts=counts(y),mandatory=len(must),
                   costs=costs,tape=tape)


def summary(rows):
    summary = {}
    for key in rows[0]['costs']:
        ms = [r['costs'][key] for r in rows]
        summary[key] = {k:sum(m[k] for m in ms) for k,v in ms[0].items() if v is not None}
    summary.update(mandatory=sum(row['mandatory'] for row in rows),
                   counts=[sum(row['counts'][j] for row in rows) for j in range(3)])
    return summary


def compare():
    result = dict(axes=AXES,policy=NEW)
    for shift in (False,True):
        rows, batches, all_values, evidence = [], [], [], []
        broken = repaired = 0
        for group in GROUPS:
            samples = [Sample(n,shift) for n in group]
            reduced, batch = run(samples)
            batches.append(batch)
            children = []
            for sample in samples:
                y, row = run([sample])
                rows.append(dict(**row, audit=sample.stats))
                children.append(y)
                all_values.extend(y)
                first = None
                for i,pt in enumerate(ORDER.points):
                    expected, _, proof = independent(sample,pt)
                    if expected != y[i]:
                        raise ValueError((sample.n,pt,expected,y[i]))
                    if proof and first is None:
                        first = proof
                if first:
                    evidence.append(first)
                if shift:
                    broken += sample.failed['broken']
                    repaired += sample.invalid_count
                print(shift,sample.n,row['counts'],row['costs']['static']['probes'],row['mandatory'],flush=True)
            assert reduced == list(map(min,zip(*children)))
        together = summary(batches)
        each = summary(rows)
        # An offline storage baseline on the complete field, unavailable for decisions.
        compressed = zlib.compress(bytes(all_values),9)
        assert zlib.decompress(compressed) == bytes(all_values)
        result['shift' if shift else 'real'] = dict(singles=rows,batches=batches,each=each,
            weakest=together,old_broken=broken,repaired_broken=repaired,verified=len(all_values),
            archived_bytes=len(compressed),witnesses=evidence)
        print(shift,each,together,len(compressed),flush=True)
    record('holdout',result)


if __name__ == '__main__':
    compare()
