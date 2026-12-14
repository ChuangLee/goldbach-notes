"""Small exact LPs for the research graph. A verifier never calls the optimizer.

The canonical problem is max c.x subject to A.x <= b and x >= 0.
Tables use named interval readings. Kernels use x = (z+, z-) and allow
one-sided or uniform error, with optional per-cell observation errors.
"""
from fractions import Fraction as Q
import hashlib
import json
from pathlib import Path
import sys


def number(x):
    if type(x) not in (int, str, Q):
        raise ValueError('use integers or rational strings')
    try:
        return Q(x)
    except ZeroDivisionError as exc:
        raise ValueError('zero denominator') from exc


def vector(v, size):
    if not isinstance(v, list) or len(v) != size:
        raise ValueError('wrong vector length')
    return [number(x) for x in v]


def dot(a, b):
    if len(a) != len(b):
        raise ValueError('dimension mismatch')
    return sum((x*y for x, y in zip(a, b)), Q())


def neg(v):
    return [-x for x in v]


def margins(p):
    """Compile signed reports D=1-left-right on an arbitrary rectangular partition.

    Each entry is u-v with 0<=u,v<=m. Minimizing sum(v) cancels any simultaneous
    flow, so an optimum gives a physical assignment with u+v<=m in every cell.
    """
    if set(p)!={'mode','m','row','col'}:
        raise ValueError('need m, row, col')
    a,b=p['row'],p['col']
    if not all(isinstance(s,list) and s for s in (a,b,p['m'])):
        raise ValueError('need nonempty margins and matrix')
    if len(p['m'])!=len(a) or any(not isinstance(s,list) or len(s)!=len(b) for s in p['m']):
        raise ValueError('matrix dimensions do not match margins')
    caps=[x for s in p['m'] for x in s]
    if any(type(x)!=int for x in a+b+caps) or min(caps)<0 or sum(a)!=sum(b):
        raise ValueError('need integer reports of equal total and nonnegative capacities')
    cells=[(i,j) for i in range(len(a)) for j in range(len(b))]
    n=len(cells)
    bounds=[]
    for axis,values in enumerate((a,b)):
        for k,r in enumerate(values):
            v=[int(ij[axis]==k) for ij in cells]
            bounds.append(dict(id=('row','col')[axis]+str(k),row=v+neg(v),lo=r,hi=r))
    labels=[s+str(i)+','+str(j) for s in ('CC','PP') for i,j in cells]
    for k,label in enumerate(labels):
        v=[0]*(2*n)
        v[k]=1
        bounds.append(dict(id=label,row=v,hi=caps[k%n]))
    return dict(mode='table',bounds=bounds,target=[0]*n+[1]*n,labels=labels)


def program(p):
    if isinstance(p,dict) and p.get('mode')=='margins':
        return program(margins(p))
    if not isinstance(p, dict) or not isinstance(p.get('target'), list) or not p['target']:
        raise ValueError('need nonempty target')
    n = len(p['target'])
    t = vector(p['target'], n)
    mode = p.get('mode', 'table')
    keys = {'mode', 'target', 'labels'}
    if 'labels' in p and (not isinstance(p['labels'], list) or len(p['labels']) != n
                          or any(not isinstance(s,str) or not s for s in p['labels'])
                          or len(set(p['labels'])) != n):
        raise ValueError('one distinct label per column')
    rows = {}
    if mode == 'table':
        keys.update(('bounds', 'sense'))
        sense = p.get('sense', 'min')
        if sense not in ('min','max') or not isinstance(p.get('bounds'), list):
            raise ValueError('need min or max and a bounds list')
        sign = -1 if sense == 'min' else 1
        c = t if sign == 1 else neg(t)
        seen = set()
        for row in p['bounds']:
            if not isinstance(row, dict) or set(row)-{'id','row','lo','hi'} or not {'lo','hi'} & set(row):
                raise ValueError('expected named row with lo or hi')
            key = row.get('id')
            if not isinstance(key, str) or not key or key in seen:
                raise ValueError('missing or duplicate reading name')
            seen.add(key)
            a = vector(row.get('row'), n)
            if 'lo' in row:
                rows[key+'.lo'] = (neg(a), -number(row['lo']))
            if 'hi' in row:
                rows[key+'.hi'] = (a, number(row['hi']))
    elif mode in ('uniform','minorant'):
        keys.update(('cells','cost'))
        if not isinstance(p.get('cells'), list):
            raise ValueError('need a list of observation masks')
        r = len(p['cells'])
        cost = vector(p.get('cost', [0]*r), r)
        if any(x < 0 for x in cost):
            raise ValueError('negative cost')
        sign, c = 1, t + neg(t)
        for i, mask in enumerate(p['cells']):
            v = vector(mask, n)
            rows[f'{i}.hi'] = (v+neg(v), cost[i])
            rows[f'{i}.lo'] = (neg(v)+v, cost[i])
        rows['mass'] = ([Q(1)]*n + [Q(mode=='uniform')]*n, Q(1))
    else:
        raise ValueError('expected table, uniform or minorant')
    if set(p)-keys:
        raise ValueError('unrecognized fields '+str(sorted(set(p)-keys)))
    return c, rows, sign


def normalize(p, denominator, lo, hi):
    """Compile c.x/(d.x) on the explicit domain 0 < lo <= d.x <= hi."""
    program(p)
    if p.get('mode','table')!='table' or not 0<number(lo)<=number(hi):
        raise ValueError('need a bounded positive denominator on a table')
    n=len(p['target'])
    vector(denominator,n)
    rows=[]
    for row in p['bounds']:
        for side in ('lo','hi'):
            if side in row:
                rows.append(dict(id=row['id']+'.'+side,
                                 row=row['row']+[str(-number(row[side]))],**{side:0}))
    rows.extend([dict(id='denominator',row=denominator+[0],lo=1,hi=1),
                 dict(id='scale',row=[0]*n+[1],lo=str(1/number(hi)),hi=str(1/number(lo)))])
    out=dict(p,target=p['target']+[0],bounds=rows)
    if 'labels' in p:
        out['labels']=p['labels']+['@scale']
    program(out)
    return out


def simplex(c, rows):
    """Two phases, slack basis and one common artificial variable, Bland pivots."""
    n, m = len(c), len(rows)
    art = n+m
    T = [a + [Q(i==j) for j in range(m)] + [Q(-1), b]
         for i, (a, b) in enumerate(rows.values())]
    basis = list(range(n, art))

    def subtract(row, factor, other):
        if not factor:
            return row
        return [v-factor*w for v,w in zip(row,other)]

    def pivot(i, j):
        scale = T[i][j]
        T[i] = [x/scale for x in T[i]]
        basis[i] = j
        for h,row in enumerate(T):
            if h != i:
                T[h] = subtract(row, row[j], T[i])

    def optimize(obj, stop):
        for row,j in zip(T,basis):
            obj = subtract(obj, obj[j], row)
        while True:
            j = next((h for h in range(stop) if obj[h] < 0), None)
            if j is None:
                return obj, None
            candidates = [(row[-1]/row[j], basis[i], i) for i,row in enumerate(T) if row[j] > 0]
            if not candidates:
                return obj, j
            i = min(candidates)[2]
            pivot(i,j)
            obj = subtract(obj, obj[j], T[i])

    def multipliers(obj):
        return {key:str(y) for key,y in zip(rows,obj[n:art]) if y}

    if T and min(row[-1] for row in T) < 0:
        pivot(min(range(m),key=lambda i:T[i][-1]), art)
        aux, ray = optimize([Q(0)]*art+[Q(1),Q(0)],art+1)
        if ray is not None:
            raise ArithmeticError('unbounded phase I')
        if aux[-1] < 0:
            return dict(status='infeasible',uses=multipliers(aux))
        if art in basis:
            i = basis.index(art)
            j = next((h for h in range(art) if T[i][h]),None)
            if j is None:
                del T[i], basis[i]
            else:
                pivot(i,j)
    obj, j = optimize(neg(c)+[Q(0)]*(m+2),art)
    point = [Q(0)]*(art+1)
    for row,h in zip(T,basis):
        point[h] = row[-1]
    result = dict(point=list(map(str,point[:n])))
    if j is None:
        return dict(result,status='optimal',uses=multipliers(obj))
    ray = [Q(0)]*(art+1)
    ray[j] = Q(1)
    for row,h in zip(T,basis):
        ray[h] = -row[j]
    return dict(result,status='unbounded',ray=list(map(str,ray[:n])))


def digest(p):
    return hashlib.sha256(json.dumps(p,sort_keys=True,separators=(',',':'),default=str).encode()).hexdigest()


def inspect(p, cert):
    """Verify feasibility, weak-duality equality, Farkas separation or a ray."""
    c, rows, sign = program(p)
    n = len(c)
    status = cert['status']
    answer = dict(status=status,sha256=digest(p))
    fields = {'optimal':{'status','point','uses'}, 'unbounded':{'status','point','ray'},
              'infeasible':{'status','uses'}}
    if status not in fields or set(cert)!=fields[status]:
        raise ValueError('invalid certificate fields')
    if status=='infeasible' and p.get('mode') in ('uniform','minorant'):
        raise ValueError('zero motion is feasible')
    if status != 'infeasible':
        x = vector(cert['point'],n)
        if min(x) < 0 or any(dot(a,x)>b for a,b in rows.values()):
            raise ValueError('infeasible point')
    if status == 'unbounded':
        d = vector(cert['ray'],n)
        if min(d)<0 or dot(c,d)<=0 or any(dot(a,d)>0 for a,b in rows.values()):
            raise ValueError('bad ray')
    else:
        if not isinstance(cert['uses'],dict) or set(cert['uses'])-rows.keys():
            raise ValueError('unknown dual row')
        y = {k:number(v) for k,v in cert['uses'].items()}
        if any(v<0 for v in y.values()):
            raise ValueError('negative multiplier')
        upper = sum((v*rows[k][1] for k,v in y.items()),Q())
        goal = c if status=='optimal' else [Q(0)]*n
        for j,h in enumerate(goal):
            if sum(v*rows[k][0][j] for k,v in y.items()) < h:
                raise ValueError('dual column violation')
        if status=='infeasible':
            if upper>=0:
                raise ValueError('no separating inequality')
        else:
            if upper!=dot(c,x):
                raise ValueError('duality gap')
            answer['value'] = str(sign*upper)
    if p.get('mode')=='margins' and status=='optimal':
        mid=n//2
        if any(v.denominator!=1 for v in x) or any(a*b for a,b in zip(x,x[mid:])):
            raise ValueError('expected an integral assignment without simultaneous flows')
        d=[int(a-b) for a,b in zip(x,x[mid:])]
        w=len(p['col'])
        answer['table']=[d[j:j+w] for j in range(0,mid,w)]
    if p.get('mode') in ('uniform','minorant'):
        v = cert['ray'] if status=='unbounded' else cert['point']
        z = [number(a)-number(b) for a,b in zip(v,v[n//2:])]
        answer['motion'] = list(map(str,z))
        if status=='optimal':
            answer['weights'] = [str(y.get(f'{i}.hi',0)-y.get(f'{i}.lo',0))
                                 for i in range(len(p['cells']))]
            answer['error'] = str(y.get('mass',0))
    return answer


def shortcut(p):
    """For nonnegative reports, return a primal/dual pair when q<=min(m).

    Run ordinary max flow. Its reachable vertices give a binary cut. To pay
    each remaining unit, use a slack edge, one reversal, then a slack edge.
    The missing rows and missing columns have no forward slack between them.
    """
    r,c,m=p['row'],p['col'],p['m']
    a,b=len(r),len(c)
    if min(r+c)<0 or any(x>sum(v) for x,v in zip(r,m)) or any(
            x>sum(v) for x,v in zip(c,zip(*m))):
        return None
    s,t=a+b,a+b+1
    cap=[[0]*(t+1) for _ in range(t+1)]
    cap[s][:a]=r
    for i,row in enumerate(m):
        cap[i][a:s]=row
    for j,x in enumerate(c):
        cap[a+j][t]=x
    while True:
        prev={s:None}
        todo=[s]
        for u in todo:
            for v,w in enumerate(cap[u]):
                if w and v not in prev:
                    prev[v]=u
                    todo.append(v)
            if t in prev:
                break
        if t not in prev:
            break
        path=[]
        v=t
        while v!=s:
            path.append((prev[v],v))
            v=prev[v]
        delta=min(cap[u][v] for u,v in path)
        for u,v in path:
            cap[u][v]-=delta
            cap[v][u]+=delta
    q=sum(cap[s])
    if q>min(map(min,m)):
        return None
    d=[[cap[a+j][i] for j in range(b)] for i in range(a)]
    # Only missing row i and missing column j have outstanding requirements.
    for i in range(a):
        for j in range(b):
            while cap[s][i] and cap[a+j][t]:
                k=next(k for k in range(b) if d[i][k]<m[i][k])
                h=next(h for h in range(a) if d[h][j]<m[h][j])
                delta=min(cap[s][i],cap[a+j][t],m[i][k]-d[i][k],m[h][j]-d[h][j])
                d[i][k]+=delta
                d[h][k]-=delta
                d[h][j]+=delta
                cap[s][i]-=delta
                cap[a+j][t]-=delta
    uses={f'col{j}.hi':'1' for j in range(b) if a+j in prev}
    for i in range(a):
        if i in prev:
            uses[f'row{i}.lo']='1'
            for j in range(b):
                if a+j not in prev:
                    uses[f'CC{i},{j}.hi']='1'
    point=[str(max(0,sign*v)) for sign in (1,-1) for row in d for v in row]
    return dict(status='optimal',point=point,uses=uses)


def solve(p):
    c,rows,_ = program(p)
    cert = shortcut(p) if p.get('mode')=='margins' else None
    if cert is None:
        cert = simplex(c,rows)
    return dict(result=inspect(p,cert),certificate=cert)


def verify(p, out):
    if not isinstance(out,dict) or not isinstance(out.get('certificate'),dict):
        raise ValueError('missing certificate')
    try:
        result = inspect(p,out['certificate'])
    except (TypeError,KeyError) as exc:
        raise ValueError('invalid certificate') from exc
    if result!=out.get('result'):
        raise ValueError('wrong problem, value or derived fields')
    return result


def case_path(record):
    root = Path(__file__).resolve().parents[2]
    path = (root/record['src']).resolve()
    if root not in path.parents or path.suffix!='.json':
        raise ValueError('expected a local JSON case')
    return path


def read_case(record):
    bundle = json.loads(case_path(record).read_text(encoding='utf-8'))
    return bundle['problem'],bundle['solution']


def command(source, check=None, drop=()):
    if source.startswith('@'):
        from atlas import records
        record = next((v for v in records('x/kg/cases.jsonl') if v['id']==source[1:]),None)
        if not record:
            raise ValueError('unknown case '+source)
        p,saved = read_case(record)
    else:
        p = json.load(sys.stdin) if source=='-' else json.loads(Path(source).read_text(encoding='utf-8'))
        saved = None
    if check is not None:
        if drop:
            raise ValueError('check the original problem before dropping a row')
        if check:
            saved = json.loads(Path(check).read_text(encoding='utf-8'))
        if saved is None:
            raise ValueError('provide the certificate file or use @case')
        return dict(verified=True,result=verify(p,saved))
    if drop:
        program(p)
        if p.get('mode','table')!='table' or set(drop)-{r['id'] for r in p['bounds']}:
            raise ValueError('drop needs existing table row names')
        p = dict(p,bounds=[r for r in p['bounds'] if r['id'] not in drop])
    return solve(p)
