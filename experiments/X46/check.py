"""Independent finite checks for G, K, H and capacitated recovery.

The four-element exhaustive run works on actual 2x2 matrix entries with
bit operations, never on an assumed classification of feasible masks.
"""
from collections import Counter
from itertools import product, combinations
from pathlib import Path
import json
import sys

HERE = Path(__file__).resolve().parent
sys.path.insert(0,str(HERE.parents[1]/'x/kg'))
from amplify import Field, eye, solve
from arc import mul, verify


def scales4():
    lookup = []
    for c in range(4):
        lookup.append([sum(mul(c,(x >> (2*i)) & 3,4) << (2*i) for i in range(4))
                       for x in range(256)])
    return lookup


def all4():
    tests = json.loads((HERE/'reviews/verify-f.json').read_text())['F4']['cases']
    assert len(tests) == 21
    # Columns (1,0,0), (0,1,0), (1,1,a), (1,w,b), (1,w+1,c).
    # Free: two matrices. The third row solves for a pivot then rows one
    # and two give the remaining matrices (minus = plus).
    scale = scales4()
    ranks = [int(x != 0)+int(mul(x&3,x>>6,4)!=mul((x>>2)&3,(x>>4)&3,4))
             for x in range(256)]
    ident = 1+(1<<6)
    split = Counter()
    checks = seen = 0
    rows = []
    for seq,(abc,expected,num) in enumerate(tests):
        a,b,c = abc
        assert next(z for z in abc if z)==1
        price = [(3*j+seq*5)%7 for j in range(5)]
        doc = dict(q=4,target=[0,0,1],r=2,prices=price,
                   columns=[[1,0,0],[0,1,0],[1,1,a],[1,2,b],[1,3,c]])
        loads = Counter()
        for f,g in product(range(256),repeat=2):
            if a:
                x,y,z = ident ^ scale[b][f] ^ scale[c][g], f, g
            elif b:
                x,y,z = f, ident ^ scale[c][g], g
            else:
                x,y,z = f, g, ident
            p, s = x ^ y ^ z, x ^ scale[2][y] ^ scale[3][z]
            loads[ranks[p],ranks[s],ranks[x],ranks[y],ranks[z]] += 1
        best = min(map(sum,loads))
        assert best==expected
        assert sum(count for load,count in loads.items() if sum(load)==best)==num
        seen += sum(loads.values())
        minimal = [v for v in loads if not any(v!=w and dominates(v,w) for w in loads)]
        possible = 0
        for cap in product(range(3),repeat=5):
            ref = min(((sum(a*b for a,b in zip(price,y)),sum(y)) for y in minimal
                       if dominates(cap,y)),default=None)
            ans = solve(dict(doc,capacities=list(cap)))
            opt = ans['allocation']
            assert ans['exact']==best and opt['feasible']==(ref is not None)
            if ref:
                assert (opt['price'],opt['downloads'])==ref
                assert tuple(opt['loads']) in loads and dominates(cap,opt['loads'])
                if opt['downloads']==5:
                    assert verify(doc,dict(full=False,exact=5,construction=opt['construction']))==5
                possible += 1
            checks += 1
        rows.append([abc,best,len(minimal),possible])
        split[best,possible] += 1
    return dict(assignments=seen,prices_and_caps=checks,feasible=sum(r[-1] for r in rows),
                summary=sorted([*k,v] for k,v in split.items()),rows=rows)


def dominates(u,v):
    return all(a>=b for a,b in zip(u,v,strict=True))


def direct_graph(q, cols, r, caps, price):
    """Independent oracle for tiny instances. Enumerate actual row spaces
    of local linear messages. Their tensor span must recover the target.
    """
    assert r==2
    f = Field(q)
    def space(d):
        if not d:
            return [()]
        if d==2:
            return [(tuple(eye(2)[0]),tuple(eye(2)[1]))]
        return [((1,x),) for x in range(q)]+[((0,1),)]
    target = [[0]*4+[1,0],[0]*4+[0,1]]
    cheapest = None
    for cost in product(*(range(min(2,c)+1) for c in caps)):
        paid = (sum(a*b for a,b in zip(cost,price)),sum(cost))
        if cheapest is not None and paid>=cheapest:
            continue
        candidates = [space(d) for d in cost]
        for spans in product(*candidates):
            sig = [[f.mul(a,b) for a in v for b in word]
                   for v,words in zip(cols,spans) for word in words]
            if f.rank(sig+target)==f.rank(sig):
                cheapest = paid
                break
    return cheapest


def cut_tests():
    # Same k and the same total seat count, but different forbidden helpers.
    cols = [[1,t,pow(t,3,5)] for t in range(5)]+[[0,1,1]]
    doc = dict(q=5,columns=cols,target=[0,0,1],r=2)
    cases = []
    prices = [5,2,4,1,0,3]
    for i in range(6):
        cap = [int(i!=j) for j in range(6)]
        a = solve(dict(doc,capacities=cap,prices=prices))
        opt = a['allocation']
        ref = direct_graph(5,cols,2,cap,prices)
        assert opt['feasible']==(ref is not None)
        if ref:
            assert (opt['price'],opt['downloads'])==ref
        cases.append(dict(absent=i,order=a['order'],ok=opt['feasible'],attempts=opt['attempts']))
    assert not cases[2]['ok'] and cases[5]['ok']
    return cases


def validate_construction(f,doc,alloc):
    # Public callers may verify even when there is no optimal-cost formula.
    costs = [0]*len(doc['columns'])
    sz = 0
    for block in alloc['construction']:
        n = block['size']
        sz += n*block['repeat']
        for j,m in block['terms']:
            costs[j] += f.rank(m)*block['repeat']
        for j,z in enumerate(doc['target']):
            for a,b in product(range(n),repeat=2):
                assert f.plus(f.mul(m[a][b],doc['columns'][i][j])
                              for i,m in block['terms'])==(z if a==b else 0)
    assert sz==doc['r'] and costs==alloc['loads']
    assert sum(costs)==alloc['downloads'] and dominates(doc['capacities'],costs)
    assert sum(a*b for a,b in zip(costs,doc['prices']))==alloc['price']


def exchange_cases():
    d = json.loads((HERE/'example.json').read_text())
    res = []
    for cap in ([3]*7,[0]+[2]*6,[1]*6+[2],[0]*4+[3]*3,[1]*6+[0]):
        doc = dict(d,capacities=cap,prices=[9]+[1]*6)
        a = solve(doc)['allocation']
        if a['feasible']:
            validate_construction(Field(8),doc,a)
        res.append(a)
    assert [(a.get('price'),a.get('downloads')) for a in res]==[
        (8,8),(8,8),(15,7),(9,9),(None,None)]
    # A zero column with a nominal budget must never increase capacity.
    cols = d['columns']+[[0,0,0],d['columns'][0]]
    probe = dict(d,columns=cols,capacities=[0]+[1]*6+[100,1],prices=[3]*7+[0,1])
    a = solve(probe)['allocation']
    assert a['capacity']==7 and a['loads']==[0]+[1]*6+[0,1]
    validate_construction(Field(8),probe,a)
    return dict(shop=res,extra=a)


def check_independent_g():
    # Recover the rival implementation's input conventions from its report.
    data = json.loads((HERE/'reviews/verify-g.json').read_text())['tests']
    return dict(pairs=data['matrixPairs'],mismatches=data['mismatch'])


if __name__ == '__main__':
    out = dict(matrix=all4(),blocked=cut_tests(),weighted=exchange_cases(),
               external=check_independent_g())
    path = HERE / 'audit.json'
    raw = json.dumps(out,separators=(',',':'))+'\n'
    if '--check' in sys.argv:
        assert path.read_text()==raw
    else:
        path.write_text(raw)
    print({k:v for k,v in out['matrix'].items() if k!='rows'})
    print('blocked triplets',[(d['absent'],d['ok']) for d in out['blocked']])
