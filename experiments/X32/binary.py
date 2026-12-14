"""What would it cost to ask only whether joint evidence was essential?"""
from learn import HERE, read, record, f


def compare(order, row, policy):
    field = f.decode(order,row['tape'],policy)
    bits = [int(y==1) for y in field]
    part = order.binary_border(bits)
    detail = {k:len(v) for k,v in part.items()}
    # Any chain of equal binary observations has potential states 0 or 2
    # at its negatives. Feasible single flips are checked in the test suite.
    b = sum(detail.values())
    necessary = order.border(field,2)
    ternary = len(necessary)
    last = max(g for _,g,_ in order.points)
    caches = {(k,(last//g)*g) for k,g,d in (order.points[i] for i in necessary)}
    costs = row.get('costs',{}).get('static',row.get('selected'))
    assert len(caches) <= costs['histograms']
    assert b >= ternary
    return dict(n=row['n'],must_binary=b,parts=detail,must_ternary=ternary,must_caches=len(caches))


def run():
    tables = {}
    for name in ['trial','holdout']:
        data = read(HERE/(name+'.json'))
        order = f.Order.grid(data['axes'])
        for tag in ['real','shift']:
            rows = [compare(order,row,data['policy']) for row in data[tag]['singles']]
            tables[name+'_'+tag] = dict(rows=rows, binary=sum(r['must_binary'] for r in rows),
                    ternary=sum(r['must_ternary'] for r in rows),
                    caches=sum(r['must_caches'] for r in rows),
                    unrelated=sum(r['parts']['unrelated'] for r in rows))
    return tables


if __name__ == '__main__':
    data = run()
    record('binary',data)
    print({k:(d['binary'],d['ternary'],d['unrelated']) for k,d in data.items()})
