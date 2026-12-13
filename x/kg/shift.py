"""Three-column erasure and four-column transports. All coefficients are integers."""
from collections import Counter, defaultdict, deque
from math import gcd


def margins(x, r):
    rows, diag, cols = Counter(), Counter(), Counter()
    for (p,s), v in x.items():
        rows[p] += v
        diag[p+r*s] += v
        cols[s] += v
    return rows,diag,cols


def winding(columns):
    a,b,c = columns
    g = gcd(b-a,c-a)
    u,v = (b-a)//g,(c-a)//g
    # Primitive column change (v-u,-v,u). Price it at one unit.
    j = pow(u,-1,v)
    return (v-u,-v,u), {a:0,b:(u*j-1)//v,c:j}


def residual(x, cap, r, prices):
    for e in sorted(cap):
        p,s = e
        a,b = ('p',p),('t',p+r*s)
        if x[e]<cap[e]:
            yield a,b,e,1,prices.get(s,0),cap[e]-x[e]
        if x[e]>0:
            yield b,a,e,-1,-prices.get(s,0),x[e]


def fill(cap, rows, diag, r):
    """Bipartite integral flow. Infeasibility yields a separating cut."""
    x = dict.fromkeys(cap,0)
    left,right = rows.copy(),diag.copy()
    while any(left.values()):
        graph = defaultdict(list)
        for arc in residual(x,cap,r,{}):
            graph[arc[0]].append(arc)
        prev = {('p',p):None for p in left if left[p]>0}
        queue = deque(prev)
        sink = None
        while queue:
            a = queue.popleft()
            if a[0]=='t' and right[a[1]]>0:
                sink = a
                break
            for arc in graph[a]:
                if arc[1] not in prev:
                    prev[arc[1]]=arc
                    queue.append(arc[1])
        if sink is None:
            return None, {v:-1 for v in prev}
        path = []
        v = sink
        while prev[v]:
            path.append(prev[v])
            v = prev[v][0]
        d = min([left[v[1]],right[sink[1]]] + [a[5] for a in path])
        for _,_,e,sign,_,_ in path:
            x[e] += sign*d
        left[v[1]] -= d
        right[sink[1]] -= d
    return x,None


def negative_cycle(arcs,nodes):
    """Bellman-Ford from a formal zero-cost source incident to every vertex."""
    dist = {v:0 for v in nodes}
    pred = {}
    for _ in nodes:
        last = None
        for arc in arcs:
            a,b,_,_,w,_ = arc
            if dist[b]>dist[a]+w:
                dist[b] = dist[a]+w
                pred[b] = arc
                last = b
        if last is None:
            return [],dist
    v = last
    for _ in nodes:
        v = pred[v][0]
    start,cycle = v,[]
    while True:
        cycle.append(pred[v])
        v = pred[v][0]
        if v==start:
            return cycle,None


def pack(x):
    return [[p,s,w] for (p,s),w in sorted(x.items()) if w]


def certificate(initial,cap,hidden,r,price,potential,stage):
    rows,diag,cols = margins(initial,r)
    a = {p:-potential.get(('p',p),0) for p in rows}
    b = {t:potential.get(('t',t),0) for t in diag}
    c = {s:-price.get(s,0) for s in cols}
    # Translation of two price families preserves every cell price. Balance
    # their L1 cost by medians. This is a local bound, not a global optimum.
    original = sum(abs(x) for family in (a,b,c) for x in family.values())
    for left,right in ((a,b),(b,c),(c,a),(a,b)):
        offsets = sorted([-z for z in left.values()]+list(right.values()))
        m = offsets[len(offsets)//2]
        for k in left:
            left[k] += m
        for k in right:
            right[k] -= m
    load = {(p,s):a[p]+b[p+r*s]+c[s] for p,s in cap}
    charge = sum(max(0,load[e])*cap[e] for e in cap if e not in hidden)
    value = sum(sum(co[k]*m[k] for k in co) for co,m in ((a,rows),(b,diag),(c,cols)))
    gap = value-charge
    peak = max([0]+[load[e] for e in hidden])
    if not 0<gap<=peak*sum(initial[e] for e in hidden):
        raise ArithmeticError('无效的下界')
    return dict(status='forced',stage=stage,row=a,diagonal=b,column=c,
                outside_charge=charge,gap=gap,peak=peak,lower_integer=(gap+peak-1)//peak,
                original_l1=original,l1=sum(abs(x) for d in (a,b,c) for x in d.values()))


def itinerary(initial,end,r,columns,unit,price):
    # Decompose the conformal difference into simple directed cycles.
    cap = {k:max(initial[k],end[k]) for k in initial}
    graph = defaultdict(list)
    for a,b,e,sign,_,_ in residual(initial,cap,r,price):
        if (end[e]-initial[e])*sign>0:
            graph[a].append((b,e,sign))
    pending = {e:abs(end[e]-initial[e]) for e in cap if end[e]!=initial[e]}
    parts = {-1:[],0:[],1:[]}
    while pending:
        p,s = next(iter(pending))
        v = ('p',p) if end[p,s]>initial[p,s] else ('t',p+r*s)
        path,seen = [],{}
        while v not in seen:
            seen[v] = len(path)
            while graph[v][-1][1] not in pending:
                graph[v].pop()
            v,e,sign = graph[v][-1]
            path.append((e,sign))
        path = path[seen[v]:]
        n = min(pending[e] for e,_ in path)
        col = Counter()
        for e,sign in path:
            pending[e] -= n
            if not pending[e]:
                del pending[e]
            col[e[1]] += sign
        z = sum(col[s]*price[s] for s in columns)
        if z not in parts or [col[s] for s in columns]!=[z*t for t in unit]:
            raise ArithmeticError('圈的列差不是 0 或一个原始单位')
        parts[z].append([n,pack(dict(path))])
    # Compress repetitions. A pair means alternate its two cycles n times.
    out = [dict(repeat=n,cycles=[x],charges=[0]) for n,x in parts[0]]
    while parts[1] and parts[-1]:
        a,b = parts[1][-1],parts[-1][-1]
        n = min(a[0],b[0])
        out.append(dict(repeat=n,cycles=[a[1],b[1]],charges=[1,-1]))
        for z in (1,-1):
            parts[z][-1][0] -= n
            if parts[z][-1][0]==0:
                parts[z].pop()
    if parts[1] or parts[-1]:
        raise ArithmeticError('未归还列差')
    return out


def erase(cells,r,slopes,target):
    """cells = [p,s,initial,upper]. Omitted cells have zero capacity."""
    if type(r) is not int or r<=0 or not slopes or type(target) is not int or any(type(q) is not int or q<=0 for q in slopes):
        raise ValueError('要求正的 r 和目标斜率')
    initial,cap = {},{}
    for p,s,x,u in cells:
        if not all(type(i) is int for i in (p,s,x,u)) or not 0<=x<=u or (p,s) in cap:
            raise ValueError('格子标签、权和容量须为整数，位置互异且 0≤权≤容量')
        initial[p,s],cap[p,s]=x,u
    rows,diag,cols = margins(initial,r)
    columns = sorted(cols)
    if len(columns)!=3:
        raise ValueError('需要三个不同列标签')
    unit,price = winding(columns)
    hidden = {e for e in cap if any(e[0]+q*e[1]==target for q in slopes)}
    free = {e:cap[e] for e in cap if e not in hidden}
    base = dict(columns=columns,unit=unit,r=r,slopes=slopes,target=target,
                initial_target=sum(initial[e] for e in hidden))
    x,info = solve(cap,free,rows,diag,cols,r)
    if x is None:
        return {**base,**certificate(initial,cap,hidden,r,*info)}
    initial_delta = info
    m = margins(x,r)
    if m!=(rows,diag,cols) or any(x[e] for e in hidden) or any(not 0<=x[e]<=cap[e] for e in cap):
        raise ArithmeticError('终态未通过边际检查')
    path = itinerary(initial,x,r,columns,unit,price)
    return dict(base,status='erasable',end=pack(x),repair=initial_delta,steps=path,
                peak_on_path=int(any(1 in step['charges'] for step in path)))


def solve(cap,free,rows,diag,cols,r):
    _,price = winding(sorted(cols))
    nodes = [('p',p) for p in rows]+[('t',t) for t in diag]
    x,cut = fill(free,rows,diag,r)
    if cut is not None:
        return None,({},cut,'cut')
    x.update({e:0 for e in cap if e not in x})
    delta = sum(price[s]*x[p,s] for p,s in cap)-sum(price[s]*cols[s] for s in cols)
    initial_delta = delta
    while delta:
        sign = 1 if delta>0 else -1
        costs = {s:sign*z for s,z in price.items()}
        cycle,dist = negative_cycle(list(residual(x,free,r,costs)),nodes)
        if not cycle:
            return None,(costs,dist,'winding')
        if sum(t[4] for t in cycle)!=-1:
            raise ArithmeticError('残量圈绕数异常')
        n = min(abs(delta),min(t[5] for t in cycle))
        for _,_,e,d,_,_ in cycle:
            x[e] += d*n
        delta -= sign*n
    if margins(x,r)!=(rows,diag,cols):
        raise ValueError('边际不相容')
    return x,initial_delta


def blind(data):
    """Construct one feasible table using only margins. Target is read afterwards."""
    def counter(pairs):
        out = Counter()
        for k,v in pairs:
            if type(k) is not int or type(v) is not int or v<0 or k in out:
                raise ValueError('边际需为互异标签及非负整数')
            out[k] = v
        return out
    r = data['r']
    rows,diag,cols = (counter(data[t]) for t in ('rows','diagonal','columns'))
    cap = {}
    for p,s,u in data['capacities']:
        if any(type(i) is not int for i in (p,s,u)) or u<0 or (p,s) in cap:
            raise ValueError('容量表必须为互异整数格及非负整数容量')
        cap[p,s] = u
    if type(r) is not int or r<=0 or len(cols)!=3 or not rows:
        raise ValueError('要求 r>0 和三列')
    if any(set(x)!=set(y) for x,y in zip(margins(cap,r),(rows,diag,cols))):
        raise ValueError('边际与容量标签不一致，需要列出零边际')
    if len({sum(x.values()) for x in (rows,diag,cols)})!=1 or (
        sum(t*v for t,v in diag.items())!=sum(p*v for p,v in rows.items())+
        r*sum(s*v for s,v in cols.items())):
        raise ValueError('总量或一阶矩不相容')
    ref,_ = solve(cap,cap,rows,diag,cols,r)
    if ref is None:
        raise ValueError('输入边际在未封锁时已经不可行')
    out = erase([[p,s,ref[p,s],u] for (p,s),u in cap.items()],r,data['slopes'],data['target'])
    out['reconstructed'] = pack(ref)
    return out


def ladder(k,gates=(),brief=False):
    """Mirrored four-column switches. Parameter d=0..k-1 marks the unique crossing."""
    if k<2 or any(i<=0 or i>=k-1 for i in gates):
        raise ValueError('要求 k≥2，临时位置编号在 1 至 k−2 之间')
    length = k-1
    slots = sorted({0,length,*gates})
    sep = 3*k+10

    def state(d,offset):
        crossing = d+1 if d else 0
        m = {(offset+3*i,3 if i<crossing else 1 if i==crossing else 0)
             for i in range(k+1)}
        m.update((offset+3*i+1,6 if i>=d else 0 if i==0 else 3) for i in range(k-1))
        return m

    begin = state(0,0)|state(length,sep)
    end = state(length,0)|state(0,sep)
    allowed = begin|end|{(3*(i+1),1) for i in slots[1:-1]}|{
        (sep+3*(length-i+1),1) for i in slots[1:-1]}
    delta = (-1,0,2,-1)
    steps = []
    for a,b in zip(slots,slots[1:]):
        for u,v,off,charge in ((a,b,0,b-a),(length-a,length-b,sep,a-b)):
            step = dict(copy=int(off!=0),start=u,end=v,charge=charge)
            if not brief:
                x,y = state(u,off),state(v,off)
                move = {e:1 if e in y else -1 for e in x^y}
                row,diag,col = margins(move,1)
                if (not (x|y)<=allowed or any(row.values()) or any(diag.values())
                        or [col[s] for s in (0,1,3,6)]!=[charge*d for d in delta]):
                    raise ArithmeticError('临时位置改写错误')
                step['change'] = pack(move)
            steps.append(step)
    return dict(k=k,r=1,columns=[0,1,3,6],unit=delta,slots=slots,
                peak=max(b-a for a,b in zip(slots,slots[1:])),
                optimum_for_gate_count=(length+len(slots)-2)//(len(slots)-1),
                cells=None if brief else [[p,s,int((p,s) in begin),1] for p,s in sorted(allowed)],
                end=None if brief else [list(e) for e in sorted(end)],steps=steps)


def upper(data):
    """Read a bound for X from the erasure certificate for U-X."""
    caps = {(p,s):u for p,s,u in data['capacities']}
    if len(caps)!=len(data['capacities']):
        raise ValueError('位置重复')
    dual = dict(data)
    for key,m in zip(('rows','diagonal','columns'),margins(caps,data['r'])):
        entries = data[key]
        if any(type(x) is not int or type(w) is not int or w<0 for x,w in entries):
            raise ValueError('边际必须非负且为整数')
        dual[key] = [[x,m[x]-w] for x,w in entries]
    proof = blind(dual)
    total = sum(u for (p,s),u in caps.items()
                if any(p+s*q==data['target'] for q in data['slopes']))
    return dict(upper_integer=total-proof.get('lower_integer',0),target_capacity=total,
                complement=proof)
