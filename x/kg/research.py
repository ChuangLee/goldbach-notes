"""Re-use archived discriminators, surface open transfers, maintain a small portfolio."""
from collections import defaultdict
from functools import lru_cache
from itertools import combinations

from atlas import HOME, dump, obj, records


def audit_caps():
    source = obj('x/rev/gen/R6/table.json')['kill']['cheapest']
    rows = []
    for c in obj('x/rev/final.json')['cuts']:
        near = c.get('nearest') or {}
        name = near.get('program','')
        if not name.startswith('cheap_'):
            continue
        file = 'x/rev/pred/worlds/'+name+'.json'
        cell = obj(file)
        archive = source[str(near['N'])+'|'+str(near['eps'])]
        case = next(t for t in archive if t['cheapest'] and t['cheapest'][2] == name)
        d, point, grouped, *_ = next(t for t in case['drops'] if t[0] == near['drop'])
        ok = (near['cap'] == point and cell['cap'] == grouped and d == cell['drop']
              and cell['kind'] == 'cell' and set(cell['cut']) == set(case['cut'])
              and (near['N'],near['eps']) == (cell['N'],cell['eps']))
        rows.append(dict(cut='cut:'+c['id'], point_cap=point, cell_cap=grouped,
                         consistent=ok, program=file))
    return rows


def panel(data, degree=1):
    """Minimum columns preserving all row distinctions on these tables, exact DP."""
    names, tables = data['leaves'], data['tables']
    rows = defaultdict(list)
    cols = []
    for name, table in tables.items():
        cols.extend(table['cols'])
        for leaf, row in zip(names, table['K']):
            rows[leaf].extend(row)
    if len(set(cols)) != len(cols) or any(len(rows[x]) != len(cols) for x in names):
        raise ValueError('世界列重复或矩阵形状错误')
    if degree>1:
        for d in range(2,degree+1):
            for subset in combinations(names,d):
                rows['&'.join(subset)] = [int(all(col)) for col in zip(*(rows[x] for x in subset))]
        rows['FALSE'] = [0]*len(cols)
        rows['TRUE'] = [1]*len(cols)
    # Distinguishing two conjunctions requires hitting their XOR support.
    # Repeated supports and strict supersets impose no further constraints.
    classes = defaultdict(list)
    for key, values in rows.items():
        bitmap = sum(z<<j for j,z in enumerate(values))
        classes[bitmap].append(key)
    xor = {x^y for x,y in combinations(classes,2)}
    constraints = []
    for mask in sorted(xor, key=lambda v:(bin(v).count("1"),v)):
        if all((old & mask) != old for old in constraints):
            constraints.append(mask)
    pairs = list(range(len(constraints)))
    options = {i:[j for j in range(len(cols)) if (v>>j)&1] for i,v in enumerate(constraints)}
    masks = [sum(1<<i for i in pairs if k in options[i]) for k in range(len(cols))]

    @lru_cache(None)
    def solve(todo):
        if not todo:
            return ()
        pivot = min((i for i in pairs if (todo >> i) & 1), key=lambda i:len(options[i]))
        return min((tuple(sorted((k,)+solve(todo & ~masks[k]))) for k in options[pivot]),
                   key=lambda t:(len(t),t))

    keep = solve(sum(1 << i for i in pairs))
    signature = {leaf:''.join(str(z[j]) for j in keep) for leaf,z in rows.items()}
    if len(set(signature.values())) != len(classes):
        raise AssertionError("投影丢失了原有的区别")
    return dict(degree=degree,available=len(cols),selected=[cols[k] for k in keep],
                predicates=len(rows),classes=len(classes),
                ties=[x for x in classes.values() if len(x)>1],
                signatures=signature,distinguished=sum(len(x)*len(y) for x,y in combinations(classes.values(),2)))


def audit():
    k = obj('x/rev/kill.json')
    splits = []
    for train, t in k['tables'].items():
        for i,j in combinations(range(len(k['leaves'])),2):
            if t['K'][i] != t['K'][j]:
                continue
            witnesses = {}
            for other,u in k['tables'].items():
                for col,x,y in zip(u['cols'],u['K'][i],u['K'][j]):
                    if x != y:
                        witnesses[other]=[col,x,y]
                        break
            splits.append(dict(train=train,pair=[k['leaves'][i],k['leaves'][j]],
                               separates=witnesses))
    sizes = [panel(k,degree) for degree in (1,2,3)]
    first = sizes[0]['signatures']
    fake = ''.join(str(int(x)&int(y)) for x,y in zip(first['OL4'],first['MLB']))
    return dict(panel=sizes[0],joint=[{k:v for k,v in p.items() if k not in ('signatures','ties')} for p in sizes[1:]],
                collision=dict(OL4_and_MLB=fake,CN3s=first['CN3s']),
                holdouts=splits,caps=audit_caps(),
                status='历史表内的可分性，不赋予公式等价关系。')


def bridges(db, key=None, include_linked=False):
    rows = records('x/kg/ports.jsonl')
    if key and key not in {r['id'] for r in rows}:
        raise ValueError('没有登记结构接口 '+key)
    links = {frozenset((a,b)) for a,b in db.execute(
        "select a,b from edge where rel like 'card:%'")}
    forks = defaultdict(set)
    for fork in obj('x/ideas/forks.json'):
        for k in fork['cards']:
            forks[k].add(fork['id'])
    out = []
    for a in rows:
        for b in rows:
            x,y = a['id'],b['id']
            if x == y or (key and key not in (x,y)):
                continue
            shared = sorted(set(a['offers']).intersection(b['needs']))
            direct = frozenset((x,y)) in links
            if not shared or (direct and not include_linked):
                continue
            out.append(dict(src=x,dst=y,interface=shared,card_link=direct,
                            distinct_forks=bool(forks[x] and forks[y] and forks[x].isdisjoint(forks[y])),
                            guard=[a['guard'],b['guard']]))
    return sorted(out,key=lambda r:(r['card_link'],not r['distinct_forks'],-len(r['interface']),
                                     r['src'],r['dst']))


def portfolio(events=None, projects=None):
    if projects is None:
        projects = records('x/kg/projects.jsonl')
    tasks = {row['id']:dict(row,state='open',history=[]) for row in projects}
    if events is None:
        events = records('x/kg/events.jsonl')
    for event in events:
        task = tasks[event['id']]
        action = event['event']
        state = task['state']
        if not event['reason'].strip() or not event['evidence']:
            raise ValueError('需要证据和具体理由')
        if action == 'reopen':
            if state != 'parked' or event['evidence'] in {s['evidence'] for s in task['history']}:
                raise ValueError('重开需要暂停后出现的不同证据')
        elif action not in {'open':['open','claim','park','finish'],
                            'active':['park','finish','release'],
                            'parked':[], 'done':[]}[state]:
            raise ValueError('非法状态变化 '+state+' -> '+action)
        task['state'] = dict(claim='active',park='parked',finish='done').get(action,'open')
        task['history'].append(event)
    return tasks


def record(db, event):
    if not db.execute("select 1 from node where id=?",(event['evidence'],)).fetchone():
        raise ValueError('请引用已存在的图节点')
    events = records('x/kg/events.jsonl')
    t = portfolio(events+[event])[event['id']]
    with (HOME/'events.jsonl').open('a',encoding='utf-8') as out:
        out.write(dump(event)+'\n')
    return t


def plan(limit, with_history=False, without=()):
    tasks = list(portfolio().values())
    bus = records('x/bus.jsonl')
    last_review = next(b for b in reversed(bus) if b[3]=='review/B' and b[2]=='res')
    claims = {}
    for seq,host,kind,ref,_ in bus:
        if kind == 'claim':
            claims[host,ref] = seq
        if kind == 'res':
            claims.pop((host,ref),None)
    live = [r for r in tasks if r['state']=='active']
    ready = [r for r in tasks if r['state']=='open']
    from atlas import dataset
    from logic import Context
    from observe import priority_map
    ctx = Context(*dataset())
    if without:
        unknown = set(without) - {x for r in ctx.missing('rev:R0') for x in r}
        if unknown:
            raise ValueError('根目标没有这些待补前提 ' + str(sorted(unknown)))
    impacts = priority_map(ctx, ready, without)
    ready.sort(key=lambda t: t['id'])
    selected = []
    while ready and len(selected)<limit:
        def priority(r):
            other = live+selected
            # Lexicographic coverage. Avoid an additive price for the leaves.
            return (r['lane'] not in {t['lane'] for t in other},
                    r['target'] not in {t['target'] for t in other},
                    impacts.get(r['id'], [None,0])[1],
                    r['world'] not in {t['world'] for t in other},
                    any(k.startswith('handoff:') for k in r['uses']),
                    r['world']=='both',r['world']=='negative')
        best = max(ready,key=priority)
        ready.remove(best)
        selected.append(best)
    notes = last_review[4][1]
    return dict(next=selected,active=live,without=sorted(set(without)),
                shared={t["id"]:impacts[t["id"]] for t in selected if t["id"] in impacts},
                parked=[{k:r[k] for k in ('id','stop','reopen')} for r in tasks if r['state']=='parked'],
                review={k:notes.get(k) for k in ('rounds','keep','stop','next','open','parked')},
                review_seq=last_review[0],recent_claims=[(h,r,n) for (h,r),n in claims.items()
                                                        if n>last_review[0]],
                **({'all':tasks} if with_history else {}))


def band(rows, r, q, s, h, target):
    """X05. Linear differences on three columns with a common finite row mask."""
    if r < 1 or q < 2 or h < 1 or s < 1:
        raise ValueError('要求 r,s,h>0 且 q>1')
    a = r*h
    allowed = set(rows)
    starts = sorted(p for p in allowed if p+a in allowed)
    # Each basis vector has four signed cells before imposing the column sums.
    unit = [(a,0,1),(0,1,-1),(a,1,-1),(0,2,1)]
    def coefficient(p):
        return sum(sign for delta,j,sign in unit if p+delta+q*r*(s+j*h)==target)
    d = {p:coefficient(p) for p in starts}
    cells = defaultdict(int)
    if len(set(d.values()))>1:
        for p,sign in [(max(starts,key=d.get),1),(min(starts,key=d.get),-1)]:
            for delta,j,w in unit:
                cells[p+delta,s+j*h] += sign*w
    return dict(starts=starts,dimension=max(0,len(starts)-1),target=target,
                locked=not cells,coefficients=d,scope='linear differences only',
                change=[[i,j,v] for (i,j),v in sorted(cells.items()) if v])

def transfer(leaves):
    """M43: can exactly one failed requirement move without changing any outside bit?"""
    data = obj('x/rev/kill.json')
    if len(set(leaves)) != len(leaves) or len(leaves)<2 or set(leaves)-set(data['leaves']):
        raise ValueError('至少选两个不同条件，取自 '+str(data['leaves']))
    out = {}
    for table,t in data['tables'].items():
        fault = {k:[] for k in leaves}
        all_true = []
        for col,values in zip(t['cols'],zip(*t['K'])):
            held = {k for k,v in zip(data['leaves'],values) if v}
            absent = set(leaves)-held
            if len(absent)==1:
                fault[next(iter(absent))].append((col,held))
            if not absent:
                all_true.append(col)
        moves = []
        for a,b in combinations(leaves,2):
            pairs = [(sorted((u^v)-set(leaves)),x,y) for x,u in fault[a] for y,v in fault[b]]
            if pairs:
                changed,x,y = min(pairs,key=lambda item:(len(item[0]),item))
                moves.append(dict(failure=[a,b],witness=[x,y],outside_changed=changed))
        out[table] = dict(all_true=all_true,single={k:len(v) for k,v in fault.items()},moves=moves)
    return out

def response(rows, columns, r, qs, target):
    """Exact primal witness or dual prices for a shared rectangular band."""
    from fractions import Fraction
    from math import lcm
    if not rows or not columns or not qs or min(qs)<2 or r<1:
        raise ValueError('需要非空行、列与倍率，r>0，q>1')
    columns = sorted(set(columns))
    qs = sorted(set(qs))
    # Tree edges carry a sign for traversing them, a chord closes its unique cycle.
    graph = defaultdict(list)
    roots = {}
    def root(v):
        roots.setdefault(v,v)
        while roots[v]!=v:
            roots[v] = roots[roots[v]]
            v = roots[v]
        return v

    def cycles():
        for p in sorted(set(rows)):
            for s in columns:
                a,b = ('p',p),('t',p+r*s)
                if root(a)!=root(b):
                    roots[root(b)] = root(a)
                    graph[a].append((b,(p,s),1))
                    graph[b].append((a,(p,s),-1))
                    continue
                prev = {b:None}
                stack = [b]
                while a not in prev:
                    v = stack.pop()
                    for u,edge,sign in graph[v]:
                        if u not in prev:
                            prev[u] = (v,edge,sign)
                            stack.append(u)
                move = {(p,s):Fraction(1)}
                while a!=b:
                    a,edge,sign = prev[a]
                    move[edge] = Fraction(sign)
                yield move

    pivots = {}
    count = 0
    first = None
    for move in cycles():
        count += 1
        vec = defaultdict(Fraction)
        for (p,s),v in move.items():
            vec[s] += v
            vec[None] += v*sum(p+q*r*s==target for q in qs)
        for s in columns:
            if not vec[s]:
                continue
            scale = vec[s]
            if s not in pivots:
                pivots[s] = ({k:v/scale for k,v in vec.items() if v},
                             {k:v/scale for k,v in move.items() if v})
                break
            old,flow = pivots[s]
            for k,v in old.items():
                vec[k] -= scale*v
            for k,v in flow.items():
                move[k] = move.get(k,0)-scale*v
        else:
            if vec[None] and first is None:
                mult = lcm(*(v.denominator for v in move.values()))
                if vec[None]<0:
                    mult = -mult
                first = [[p,s,int(v*mult)] for (p,s),v in sorted(move.items()) if v]
    prices = {}
    dual = None
    if first is None:
        for s in reversed(columns):
            vec,_ = pivots.get(s,({},{}))
            prices[s] = vec.get(None,Fraction())-sum(prices[t]*vec.get(t,0) for t in prices)
        # One gauge per component. Read back a certificate from its tree.
        potentials = {}
        for v in graph:
            if v in potentials:
                continue
            potentials[v] = Fraction()
            stack = [v]
            while stack:
                u = stack.pop()
                for w,(p,s),_ in graph[u]:
                    if w not in potentials:
                        score = sum(p+q*r*s==target for q in qs)
                        potentials[w] = score-prices[s]-potentials[u]
                        stack.append(w)
        for p in set(rows):
            for s in columns:
                total = potentials['p',p]+potentials['t',p+r*s]+prices[s]
                if total != sum(p+q*r*s==target for q in qs):
                    raise ArithmeticError('对偶系数与目标不匹配')
        dual = dict(row={v:str(x) for (k,v),x in potentials.items() if k=='p'},
                    diagonal={v:str(x) for (k,v),x in potentials.items() if k=='t'},
                    l1=str(sum(map(abs,potentials.values()))+sum(map(abs,prices.values()))))
    return dict(target=target,cycle_rank=count,column_rank=len(pivots),dual=dual,
                dimension=count-len(pivots),locked=first is None,
                prices={s:str(v) for s,v in prices.items()},change=first or [],
                scope='linear differences only, shared multipliers '+str(qs))
