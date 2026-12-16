"""Post-hoc composite-only baselines. See app.md for the information budget."""
from collections import Counter, defaultdict, deque
import json
import sys
import app


def cover(left,right,cross):
    # Edmonds-Karp on a directed prize collecting vertex cover network.
    # Positive nodes = right bins, negative = left, source/target outside.
    source, target = 's', 't'
    cap = defaultdict(Counter)
    for j,c in right.items():
        cap[source][j] = c
    for (i,j),c in cross.items():
        cap[j][-i] = 2*c
    for i,c in left.items():
        cap[-i][target] = c
    cost = 0
    while True:
        seen, q = {source: None}, deque([source])
        while q and target not in seen:
            v = q.popleft()
            for u,c in cap[v].items():
                if c > 0 and u not in seen:
                    seen[u] = v
                    q.append(u)
        if target not in seen:
            return {i for i in left if -i in seen}, {j for j in right if j not in seen}, cost
        delta, v = 10**9, target
        while v != source:
            delta = min(delta, cap[seen[v]][v])
            v = seen[v]
        v = target
        while v != source:
            u = seen[v]
            cap[u][v] -= delta
            cap[v][u] += delta
            v = u
        cost += delta


def compare(table, lam, words=False):
    n = len(table)
    left = Counter(i for x,i,j in table if i)
    right = Counter(j for x,i,j in table if j)
    cross = Counter((i,j) for x,i,j in table if i and j)
    base = n - sum(left.values()) - sum(right.values())

    def optimize_left(h):
        counts = Counter()
        for (i,j),size in cross.items():
            if j not in h:
                counts[i] += size
        return {i for i in left if 2*counts[i] > left[i]}

    def optimize_right(a):
        counts = Counter()
        for (i,j),size in cross.items():
            if i not in a:
                counts[j] += size
        return {j for j in right if 2*counts[j] > right[j]}

    def score(a,h):
        cost_left = sum(left[i] for i in a)
        cost_right = sum(right[j] for j in h)
        paid = sum(size for (i,j),size in cross.items() if i in a or j in h)
        overlap = sum(size for (i,j),size in cross.items() if i in a and j in h)
        bound = base + 2*paid - cost_left - cost_right
        return [bound, cost_left, cost_right, paid, overlap, sorted(a), sorted(h)]

    a0, h0 = optimize_left(set()), optimize_right(set())
    methods = {'left': score(a0,set()), 'right': score(set(),h0),
               'independent': score(a0,h0),
               'left_first': score(a0,optimize_right(a0)),
               'right_first': score(optimize_left(h0), h0)}
    a, h, cost = cover(left,right,cross)
    methods['opt'] = score(a,h)
    assert methods['opt'][0] == base + 2*sum(cross.values()) - cost
    best = methods['opt'][0]
    assert best == sum(1 for x,i,j in table if not i and not j) - lam
    assert max(v[0] for v in methods.values()) <= best
    once = max(methods[k][0] for k in ['left_first','right_first'])
    if words:
        return {'base':base,'L':sum(left.values()),'R':sum(right.values()),
                'CC':sum(cross.values()),'methods':methods}
    return methods['independent'][0], once, best


def main(write):
    results = json.loads((app.ROOT/'results.json').read_text())
    f = app.sieve(max(app.HOLD))
    cases = {str(row['n']): compare(app.rows(row['n'],f),row['tests']['full']['lambda'],True)
             for row in results['cases']}
    after = []
    for n,d,g,c,l,r,lam,cap3,fixed in results['transfer']['rows']:
        both, once, best = compare(app.rows(n,f), lam)
        after.append([n, int(lam < g <= min(l,r)), both, once, best])
    summary = {}
    for name, col in [('independent',2),('greedy',3),('opt',4)]:
        summary[name] = {'positive': sum(row[col]>0 for row in after),
                         'strict_positive': sum(row[col]>0 and row[1] for row in after),
                         'strict_optimal': sum(row[col]==row[4] and row[1] for row in after),
                         'strict_missed_first': [row[0] for row in after if row[1] and row[col]<=0][:8],
                         'max_loss': max(max(0,row[4])-max(0,row[col]) for row in after)}
    obj = {'fields':['N','strict','independent_raw','greedy_raw','optimal_raw'],
           'case_fields':['raw','A_count','H_count','K_count','overlap','A_labels','H_labels'],
           'cases':cases,'summary':summary,'rows':after}
    path = app.ROOT/'compare.json'
    if write:
        path.write_text(json.dumps(obj, sort_keys=True, separators=(',',':'))+'\n')
    assert json.loads(path.read_text()) == obj
    print(cases['6000'])
    print(summary)


if __name__ == '__main__':
    main('--write' in sys.argv)
