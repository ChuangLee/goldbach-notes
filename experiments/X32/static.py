"""Use only first-batch real tapes to choose a three-bit program."""
from learn import record, read, HERE, digest
from periods import POLICY, ORDER, f

RATIOS = [[1,4],[1,3],[1,2],[2,3],[1,1],[3,2],[2,1],[4,1]]


def fit():
    first = read(HERE/'trial.json')['real']['singles']
    fields = [f.decode(ORDER,row['tape'],POLICY) for row in first]
    scores = []
    for ratio in RATIOS:
        probes = bits = 0
        for field in fields:
            m = f.Memory(ORDER)
            assert m.solve(field.__getitem__,dict(ratio=ratio)) == field
            probes += len(m.trace)
            bits += sum(map(len,m.tape))
        scores.append([probes,bits])
    best = min(range(len(scores)),key=scores.__getitem__)
    return dict(ratios=RATIOS, index=best, scores=scores, policy=dict(ratio=RATIOS[best]),
                plan=digest(HERE/'repair-plan.json'), train=digest(HERE/'trial.json'))


if __name__ == '__main__':
    out = fit()
    record('static',out)
    print(out)
