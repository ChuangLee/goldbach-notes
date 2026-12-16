"""Typed working state, atomic observations and replayable context selection."""
from itertools import combinations
import json

import atlas
import conclusion
import measure
import prior
import pulse


def size(value):
    return len(pulse.encode(value).encode('utf-8'))+1


def cost(k,card):
    # One comma per card. The empty frame pays one byte too little.
    return size({k:card})-2


def controls(db,focus,keys):
    selected = {k for k, in db.execute("select b from edge where a=? and rel='control'",(focus,))}
    if not selected.issubset(keys):
        raise ValueError('stale or missing comparison input for '+focus)
    return list(dict.fromkeys(k for k in keys if k in selected))


def request(header,order,direct,readings):
    role = header['role']
    core = [header['target']]
    if role in ('lead','opponent'):
        core.append(header['world'])
    core += [k for k in direct if k.startswith('case:')][:1]
    core += [k for k in direct if k.startswith('proc:')][:1]
    core += [k for k in direct if k.startswith('term:')]
    # Retain independent role material before filling from the ordinary ranking.
    extra = []
    if role=='reverse':
        extra = ['rev:'+p[2:] for p in header['need']['first'] or [] if p.startswith('o:')]
    elif role in ('opponent','lead'):
        extra = [k for k in order if k.startswith('adv:')][:1]
    else:
        extra = [k for k in order if k.startswith('tool:')][:2]
    groups = dict(core=core,read=readings,move=[k for k in direct if k.startswith('il:')][:1],
                  tool=[k for k in direct if k.startswith('tool:')][:1],role=extra)
    return dict(header=header,order=order,groups=groups)


def envelope(header,cards):
    return dict(id=pulse.digest([header,cards]),header=header,cards=cards)


def choose(spec,charge,policy):
    """The priority model works on keys and exact wire costs, never on prose."""
    h = spec['header']
    groups = spec['groups']
    readings = groups['read']
    if policy=='legacy':
        sequence = []
    elif policy=='first':
        sequence = ['core','read']
    else:
        sequence = ['core',*policy]
    checks = h.get('controls',[])
    if checks:
        h = dict(h,controls=dict(ids=checks,complete=True))
        if not sequence:
            sequence = ['core','move','tool']
        sequence.insert(sequence.index('role') if 'role' in sequence else len(sequence),'controls')
    atomic = policy not in ('legacy','first') and bool(readings)
    if atomic:
        h = dict(h,observations={'count':len(readings),'complete':True})
    def pack(header,omit=False):
        budget = header['limit']-size(envelope(header,{}))
        if budget<0:
            raise pulse.FrameTooSmall('byte limit below mandatory handoff, increase --bytes')
        remaining = budget+1
        chosen = {}
        def insert(keys):
            nonlocal remaining
            pending = list(dict.fromkeys(k for k in keys if k not in chosen))
            bill = sum(charge(k) for k in pending)
            if bill<=remaining:
                remaining -= bill
                chosen.update(dict.fromkeys(pending))
        for group in sequence:
            if group=='controls':
                if header['controls']['complete']:
                    insert(checks)
                continue
            if group=='read' and omit:
                continue
            if group=='read' and atomic:
                insert(readings)
            else:
                for k in groups[group]:
                    if k not in checks:
                        insert([k])
        for k in spec['order']:
            if k not in chosen and k not in checks and not (atomic and k in readings):
                insert([k])
            if remaining<41:
                break
        return list(chosen)
    keys = pack(h)
    if atomic and not set(readings)<=set(keys):
        h = dict(h,observations={'count':len(readings),'complete':False,'missing':readings})
        keys = pack(h,True)
    if checks and not set(checks)<=set(keys):
        h = dict(h,controls=dict(ids=checks,complete=False))
        keys = pack(h,atomic and not h['observations']['complete'])
        # The wire encoding of false costs one extra byte. Recheck the boundary.
        if atomic and h['observations']['complete'] and not set(readings)<=set(keys):
            h = dict(h,observations={'count':len(readings),'complete':False,'missing':readings})
            keys = pack(h,True)
    return h,keys


def allocate(spec,fetch):
    cards = {}
    def charge(k):
        if k not in cards:
            cards[k] = fetch(k)
        return cost(k,cards[k])
    header,keys = choose(spec,charge,POLICY)
    out = envelope(header,{k:cards[k] for k in keys})
    if size(out)>header['limit']:
        raise ValueError('wire budget exceeded')
    return out


def control_card(k,card,shared):
    """Retain version, replay selector and scope. Only identical guards can be factored."""
    rev,_,payload = card
    if k.startswith('proc:'):
        return [rev,'run @'+k[5:],None if shared else payload[1]]
    if k.startswith('case:'):
        return [rev,payload[-1],payload[1:4]]
    if k.startswith('fiber:'):
        return [rev,payload[-1],payload[1]]
    raise ValueError('unknown comparison input '+k)


def common_guard(ids,fetch):
    if ids and all(k.startswith('proc:') for k in ids):
        scopes = {fetch(k)[2][1] for k in ids}
        if len(scopes)==1:
            return scopes.pop()


def project(spec,fetch,rows):
    """Factor equal input fields once. A numeric projection only cites the measurement."""
    full = allocate(spec,fetch)
    checks = spec['header'].get('controls',[])
    if not rows and not checks:
        return full
    g = spec['groups']
    required = set(g['core']+g['read']+g['move']+g['tool']+spec['header'].get('controls',[]))
    if required<=full['cards'].keys():
        return full
    # Keep the original full statement in the graph. Include scope verbatim even in
    # the smaller projection. Missing is different from any scalar, including zero.
    common = {}
    shared = common_guard(checks,fetch)
    for area in (('target','domain') if rows else ()):
        sample = next(iter(rows.values()))[area]
        common[area] = {k:x for k,x in sample.items() if all(
            k in m[area] and pulse.encode(m[area][k])==pulse.encode(x) for m in rows.values())}
    def typed(k):
        card = fetch(k)
        if k in checks:
            return control_card(k,card,shared)
        if k not in rows:
            return card
        m = rows[k]
        delta = [{a:b for a,b in m[z].items() if a not in common[z]} for z in ('target','domain')]
        return [card[0],card[1],[m['metric'],m['value'],*delta,card[2][3]]]
    h = dict(spec['header'])
    if common:
        # Empty shared fields cost bytes with no information. Presence of the
        # base, including {}, still marks the projected numeric representation.
        h['measurement_base'] = {k:v for k,v in common.items() if v}
    if shared:
        h['control_scope'] = shared
    small = dict(spec,header=h)
    agenda = h.get('agenda',{})
    variants = [small]
    if agenda.get('active') or agenda.get('carried'):
        # The full claim list is in pulse. Keep a versioned pointer when it
        # would otherwise split controls or displace the measured comparison.
        live = {k:v for k,v in agenda.items() if k not in ('active','carried')}
        live['claims'] = ['pulse',pulse.digest(agenda)]
        variants.append(dict(small,header=dict(h,agenda=live)))
    for variant in variants:
        try:
            view = allocate(variant,typed)
        except pulse.FrameTooSmall:
            continue
        if required<=view['cards'].keys():
            return view
    return full


def readings(view):
    """Decode a compact frame without a database. Full cards stay in the graph."""
    pulse.verify(view)
    h = view['header']
    if 'measurement_base' not in h:
        raise ValueError('expected projected measurements')
    base = h['measurement_base']
    out = {}
    for k,(_,_,card) in view['cards'].items():
        # Full knowledge cards have a relation string in slot 1.
        if not k.startswith('fact:') or type(card[1]) not in (int,float):
            continue
        metric,value,target,domain,scope = card
        out[k] = dict(metric=metric,value=value,scope=scope,
                      target={**base.get('target',{}),**target},domain={**base.get('domain',{}),**domain})
    if len(out)!=h['observations']['count']:
        raise ValueError('missing projected measurements')
    return out


# The selected order is replayed against a frozen development and test split.
POLICY = ('read','move','tool','role')


def state(db,focus):
    """Project a task or a fact into checked machine inputs for the next operation."""
    name = focus.removeprefix('task:')
    task = pulse.tasks_at(db).get(name)
    if task:
        focus = 'task:'+name
        keys = list(dict.fromkeys([task['target'],*task['uses']]))
    else:
        if not focus.startswith(('fact:','term:','proc:','tool:')):
            raise ValueError('expected a project, fact, term, procedure or tool id')
        keys = [focus]
    measured = dict(measure.active(db))
    parser = atlas.il_parser()
    cards = {}
    facts = []
    for k in keys:
        if db.execute("select 1 from edge where rel='supersedes' and b=?",(k,)).fetchone():
            raise ValueError('superseded input '+k)
        kind,title,raw,path = pulse._node(db,k)
        revision,source,_ = pulse.evidence(db,k)
        data = dict(kind=kind,revision=revision,source=source,title=title)
        if kind=='instrument':
            data['does'] = json.loads(raw).get('does',title)
        if kind=='term':
            _,op,inputs,guard,param,rival,via=json.loads(raw)
            data.update(op=op,inputs=inputs,guard=guard,parameters=param,
                        rival=rival,uses=via,replay='python3 x/kg think run '+k)
        if kind=='procedure':
            item = json.loads(raw)
            data.update(signature=item['signature'],code=item['body'],guard=item['scope'],
                        uses=item['uses'],sha256=item['sha256'])
            if item['signature']==['start','reading']:
                data.update(replay='python3 x/kg think run '+k)
        if kind in ('certificate','fiber'):
            item = json.loads(raw)
            data.update(guard=item['scope'],sha256=item['sha256'])
        if kind=='knowledge':
            row = json.loads(raw)
            data.update(guard=row['scope'],**conclusion.view(row))
            if k in measured:
                data['measure'] = measure.check(measured[k])
                facts.append(k)
        if kind=='il':
            r = parser.parse(raw)
            data.update(op=r['g'],args=r['kv'],claim=r['claim'],
                        facts=list(prior.current(db,prior.direct(db,k))))
        cards[k] = data
    contrasts = []
    for a,b in combinations(facts,2):
        v = measure.contrast(a,b,cards[a]['measure'],cards[b]['measure'])
        contrasts.append([a,b,v['status'],v['changes'],v['delta']])
    moves = []
    for k in keys:
        for rel,t,raw in db.execute("""select e.rel,e.b,n.body from edge e join node n on n.id=e.b
                where e.a=? and e.rel like 'grow:%' and not exists
                (select 1 from edge z where z.rel='supersedes' and z.b=e.b)
                order by e.rel,e.b""",(k,)):
            step = next(s for s in json.loads(raw)['steps'] if s['from']==k)
            moves.append([k,rel[5:],t,step['move'],step['guard']])
    h = dict(v=1,role='state',focus=focus,target=keys[0],observations=facts,
             compare=contrasts,moves=moves)
    if task:
        group = controls(db,focus,keys)
        if group:
            h['controls'] = dict(ids=group,complete=True)
        h.update(question=task['question'],stop=task['stop'],success=task['success'],
                 reopen=task.get('reopen'),status=task['state'])
    return envelope(h,cards)
