"""Budgeted agent views. A frame is a projection, never a new evidence source."""
from collections import Counter
import hashlib
import json
from pathlib import Path

import atlas
import conclusion
import prior
import measure
import relay
from logic import Context
from recall import Memory
from research import plan, portfolio


ROLES = {
    'forward':'变换同一对象，给出能重放的读数',
    'reverse':'从缺失前提倒推必须联读的量',
    'opponent':'保持已交读数，给出反模型或最小冲突',
}
VERSION = 1


def encode(obj):
    return json.dumps(obj, ensure_ascii=False, sort_keys=True, separators=(',',':'))


def digest(obj):
    return hashlib.sha256(encode(obj).encode()).hexdigest()[:24]


def load(path):
    return json.loads(Path(path).read_text(encoding='utf-8'))


def recall(claim, work=None, limit=5, peers=(), reserve=0, db=None):
    mem = Memory(atlas.il_graph(db), atlas.records('x/bus.jsonl'))
    keys = mem.rank(claim,'live' if work else 'anchored',peers,work)
    hits = [dict(id=k, at=r['file']+'#'+str(r['n']), grade=r['g'], claim=r['claim'],
                 closed=k in mem.closed) for k in keys[:limit] for r in [mem.rows[k]]]
    if db is not None:
        for hit in hits:
            hit['facts'] = list(prior.current(db,prior.direct(db,hit['id'])))
    if reserve:
        return dict(hits=hits, reserve=keys[limit:limit+reserve])
    return hits


def active(bus):
    # Hub numbers are reservations. Fold in append order, including late results.
    pending = {}
    for seq, host, kind, ref, body in bus:
        if kind=='claim':
            pending[host,ref] = seq
        elif kind=='res':
            pending.pop((host,ref), None)
    return sorted(([h,r,i] for (h,r),i in pending.items()), key=lambda x:-x[2])


def tasks_at(db):
    def records(kind):
        return [json.loads(raw) for raw, in db.execute(
            'select body from node where kind=? order by rowid',(kind,))]
    return portfolio(events=records('event'),projects=records('project'))


def agenda(graph=None):
    parser = atlas.il_parser()
    rows = list(parser.lines(parser.files([]))) if graph is None else list(graph['nodes'].values())
    bets, _, due = parser.due(rows)
    cuts = Counter(c[0] for c in atlas.records('x/rev/cuts.jsonl'))
    last = max(cuts)
    archive = atlas.obj('x/rev/final.json')
    bus = atlas.records('x/bus.jsonl')
    review = next(b[0] for b in reversed(bus) if b[2]=='res' and b[3]=='review/B')
    return dict(live=[last,cuts[last]], selected=[archive['round'],len(archive['cuts'])],
                review=review, active=[a for a in active(bus) if a[-1]>review],
                carried=[a[-1] for a in active(bus) if a[-1]<=review],
                open=len(bets), due=due)


def _node(db, key):
    row = db.execute('select kind,title,body,path from node where id=?',(key,)).fetchone()
    if not row:
        raise ValueError('unknown node '+key)
    return row


def evidence(db, key):
    kind, title, raw, path = _node(db,key)
    if kind=='il':
        title = raw
    elif kind=='term':
        _,op,args,guard,_,rival,_ = json.loads(raw)
        title = ['think run '+key,op,args,guard,rival]
    elif kind=='procedure':
        d = json.loads(raw)
        title = [d['signature'],d['scope'],d.get('recipe',d['body'])]
    elif kind=='fiber':
        d = json.loads(raw)
        title = [d['target'],d['scope'],d['n'],'python3 x/kg fibers '+d['id']+' --minimum']
    elif kind in ('knowledge','instrument','coord','reverse','paper','reading','adversary','certificate'):
        d = json.loads(raw)
        if kind=='knowledge':
            title = conclusion.compact(d)
        if kind=='certificate':
            title = [d['title'],d['status'],d['value'],d['scope'],'price @'+d['id']+' --check']
        if kind=='instrument':
            path, title = d.get('src',path), d.get('does',title)
        if kind=='coord':
            title = d.get('form',title)
        if kind=='reverse':
            title = [d['st'],d['stmt']]
        if kind=='paper':
            title = [d['access'], d['locator'], d['gap']]
        if kind=='reading':
            title = [d['target'],d['label'],d['state']]
            if d['raw'].get('adv_reason'):
                title.append(d['raw']['adv_reason'])
        if kind=='adversary':
            title = d['def']
    # Preserve exact scopes of selected facts or omit the entire record.
    revisions = db.execute("""select e.rel,e.a,n.body from edge e join node n on n.id=e.a
                              where e.b=? and e.rel in ('settles','replies_to','supersedes')
                              order by e.rel,e.a""",(key,)).fetchall()
    # Fingerprint registered code in the checkout, never arbitrary paths from cards.
    code = None
    if kind=='term':
        import terms
        code = terms.revision(db,key)
    if kind=='instrument' and isinstance(path,str):
        p = (atlas.ROOT/path).resolve()
        prefixes = ('x/kg/','x/il/','x/rev/gen/','experiments/')
        if (p.is_relative_to(atlas.ROOT) and path.startswith(prefixes)
                and p.relative_to(atlas.ROOT).as_posix()==path and p.is_file()
                and p.suffix in ('.py','.sh','.md','.gp','.cpp','.c')):
            code = hashlib.sha256(p.read_bytes()).hexdigest()
    return [digest([raw,path,revisions,code]),path,title]


def support(keys):
    ctx = Context(*atlas.dataset())
    # A proposed/diagnostic observation is allowed to have no support yet.
    goal = next((k for k in keys if ctx.labels.get(k)), keys[0])
    if goal not in ctx.labels:
        return dict(goal=goal,routes=0,first=None)
    routes = ctx.missing(goal)
    seeds = set(keys)
    def priority(path):
        return (-sum('rev:'+k.split(':')[-1] in seeds for k in path),len(path),sorted(path))
    ranked = sorted(routes,key=priority)
    return dict(goal=goal, routes=len(routes), first=sorted(ranked[0]) if ranked else None)


def lanes(db, seeds, question, readings, g=None):
    # Independent candidates. A correction replaces its predecessor even when
    # only the predecessor is mentioned in the task.
    ordered = dict.fromkeys(seeds)
    # Keep the task's own falsification tables ahead of incidental neighbors.
    negative = dict.fromkeys(k for k in ordered if k.startswith('fiber:'))
    facts, moves = {}, {}
    for key in ordered:
        for rel, dst in db.execute("""select rel,b from edge where a=?
                and (rel in ('compares','exit','uses','records','cites','source:countermodel','replay')
                or rel like 'grow:%') order by rel,b""",(key,)):
            if dst.startswith('fact:'):
                facts[dst] = None
            if rel.startswith('grow:') or dst.startswith(('coord:','tool:')):
                moves[dst] = None
            if rel in ('source:countermodel','replay'):
                negative[dst] = None
        if key.startswith('fact:'):
            facts[key] = None
        if key.startswith('il:'):
            facts.update(dict.fromkeys(prior.direct(db,key)))
    # Explicit inputs outrank the many incidental sheets attached to a whole round.
    def relevance(k):
        fact = json.loads(_node(db,k)[2])
        return (k in ordered,len(set(fact['targets']) & ordered.keys()),
                fact['relation'] not in ('rejected','lead'),fact['date'])
    active = sorted(prior.current(db,facts),key=relevance,reverse=True)
    old = facts.keys()-set(active)
    facts = active
    for k in facts:
        if json.loads(_node(db,k)[2])['relation'] in ('boundary','rejected'):
            negative[k] = None
    if g is None:
        g = atlas.il_graph(db)
    mem = Memory(g,atlas.records('x/bus.jsonl'))
    related = [a for a,rel,b in g['edges'] if b in ordered and a not in mem.closed]
    related = list(dict.fromkeys([k for k in ordered if k in mem.rows and k not in mem.closed]+related))
    peers = [mem.rows[k]['claim'] for k in related]
    ranked = mem.rank(question,'anchored',peers)
    positions = {k:i for i,k in enumerate(ranked)}
    related.sort(key=lambda k:(k not in ordered,positions.get(k,len(ranked))))
    for k in related:
        r = mem.rows[k]
        if r['g']=='x' or r['kv'].get('verdict')=='contest':
            negative[k] = None
    readings_here = [k for k,d in readings.items() if d[0] in ordered]
    # An IL action can be the only link to its executable instrument.
    for a,rel,b in g['edges']:
        if rel=='uses' and b.startswith('tool:') and a in related:
            if db.execute('select 1 from node where id=?',(b,)).fetchone():
                moves[b] = None
    # The world file names global control cases even for tasks with no local reading.
    controls = control_cases(readings)
    reverse = [k for k in ordered if k.startswith('rev:')]
    reverse += [k for k in ordered if k not in reverse and k not in (old | mem.closed)]
    tools = [k for k in ordered if k.startswith(('coord:','tool:'))]
    tools.sort(key=lambda k:not k.startswith('tool:'))
    # layout reserves one procedure. Keep the rest reachable when a forward
    # reader widens its budget, even with a long list of incidental IL matches.
    programs = [k for k in ordered if k.startswith(('proc:','term:'))]
    return {
        'forward': [tools, list(moves), [k for k in related if mem.rows[k]['g']=='+'],
                    [k for k in ranked if k not in related and k not in mem.closed
                     and mem.rows[k]['file']!='state.il'],facts,related,programs],
        'reverse': [reverse, facts, [k for k in related if mem.rows[k]['g'] in '>?'],tools,related],
        'opponent': [readings_here,list(negative),controls,facts,reverse,related],
    }, old


def control_cases(readings):
    """One marked pass and one failure. Additional proposals remain queryable."""
    cases = {}
    for k,(_,label,state) in readings.items():
        if label in ('passes','kills') and state=='proposed':
            cases.setdefault(label,k)
    return list(cases.values())


def interleave(streams):
    for i in range(max(map(len,streams),default=0)):
        for stream in streams:
            if i<len(stream):
                yield stream[i]


class FrameTooSmall(ValueError):
    """Even the mandatory header exceeds the selected byte limit."""


def layout(db, focus=None, role='lead', limit=4096):
    if role not in ('lead',*ROLES) or type(limit)!=int or not 1<=limit<=1000000:
        raise ValueError('invalid role or byte limit')
    tasks = tasks_at(db)
    if not focus:
        choices = plan(1)['next']
        focus = choices[0]['id'] if choices else 'rev:R0'
    name = focus.removeprefix('task:')
    task = tasks.get(name)
    if task:
        focus = 'task:'+name
        keys = [task['target'],*task['uses']]
        question = task['question']
    else:
        keys = [focus]
        question = _node(db,focus)[1]
    readings = relay.status(db)
    world = atlas.obj('x/rev/adversary.json')['id']
    graph = atlas.il_graph(db)
    streams, stale = lanes(db,keys,question,readings,graph)
    if focus in stale:
        raise ValueError('该判断已有勘误，请沿 supersedes 读取 '+focus)
    info = agenda(graph)
    header = dict(v=VERSION, role=role, limit=limit, focus=focus, target=keys[0],
                  brief=question, agenda=info, world=world, goal=ROLES.get(role,'合并三路并选下一次变异'))
    if task:
        header.update(stop=task['stop'],success=task['success'],state=task['state'])
    if role in ('reverse','lead'):
        header['need'] = support(keys)
    if role in ('opponent','lead'):
        controls = control_cases(readings)
        header['adv'] = {k:d for k,d in readings.items() if d[0] in keys or k in controls}
        header['admissions'] = dict(Counter(d[2] for d in readings.values()))
    # Hash the complete focus and standard world, even if they don't fit in the view.
    header['scope'] = digest([evidence(db,k)[0] for k in [focus,world,keys[0]]])
    out = dict(id='0'*24, header=header, cards={})
    if len(encode(out).encode())+1>limit:
        raise FrameTooSmall('byte limit below mandatory handoff, increase --bytes')
    if role=='lead':
        streams = [list(interleave(streams[r])) for r in ROLES]
    else:
        streams = streams[role]
    fixed = [keys[0]]
    if role in ('opponent','lead'):
        fixed += [world]
    fixed += [k for k in keys if k.startswith('case:')][:1]
    fixed += [k for k in keys if k.startswith('proc:')][:1]
    fixed += [k for k in keys if k.startswith('term:')]
    if role=='reverse':
        fixed += ['rev:'+p[2:] for p in header['need']['first'] or [] if p.startswith('o:')]
    if role=='lead':
        # Reserve one independent slot for evidence and one for a runnable move.
        fixed += streams[0][:1]
        fixed += [k for k in streams[1] if k.startswith('fact:')][:1]
        fixed += [k for k in streams[0] if k.startswith('tool:')][:1]
    order = list(dict.fromkeys(fixed+list(interleave(streams))))
    order = [k for k in order if k not in stale]
    direct = [k for k in keys[1:] if k not in stale] if task else []
    return header,order,direct


def frame(db, focus=None, role='lead', limit=4096):
    header,order,direct = layout(db,focus,role,limit)
    rows = {}
    for k in direct:
        if k.startswith('fact:'):
            m = json.loads(_node(db,k)[2]).get('measure')
            if m is not None:
                rows[k] = measure.check(m)
    import memory
    checks = memory.controls(db,header['focus'],direct)
    if checks:
        header['controls'] = checks
    spec = memory.request(header,order,direct,list(rows))
    return memory.project(spec,lambda k:evidence(db,k),rows)


def verify(frame):
    if (not isinstance(frame,dict) or set(frame)!={'id','header','cards'} or
            not isinstance(frame['cards'],dict) or not isinstance(frame['header'],dict) or
            frame['id']!=digest([frame['header'],frame['cards']])):
        raise ValueError('invalid context or digest')


def delta(before, after):
    verify(before)
    verify(after)
    for k in ('v','role','focus'):
        if before['header'][k]!=after['header'][k]:
            raise ValueError('context mismatch '+k)
    diff = dict(base=before['id'],id=after['id'])
    if diff['base']!=diff['id']:
        a,b = before['cards'],after['cards']
        diff.update(drop=sorted(set(a)-set(b)),put={k:v for k,v in b.items() if a.get(k)!=v})
        prev,now = before['header'],after['header']
        diff['header'] = {k:v for k,v in now.items() if prev.get(k)!=v or k not in prev}
        diff['unset'] = sorted(set(prev)-set(now))
    return diff


def apply(before, change):
    verify(before)
    if change['base']!=before['id']:
        raise ValueError('wrong base')
    cards = {k:v for k,v in before['cards'].items() if k not in change.get('drop',[])}
    cards.update(change.get('put',{}))
    header = {k:v for k,v in before['header'].items() if k not in change.get('unset',[])}
    header.update(change.get('header',{}))
    out = dict(id=change['id'],header=header,cards=cards)
    if delta(before,out)!=change:
        raise ValueError('noncanonical delta')
    return out


def frame_for_reads(db, focus, role, reads, limit=4096, ceiling=32768):
    """Replay a known reading list. Widen the role view only if a card was displaced."""
    if not (isinstance(reads,(list,tuple)) and reads and
            all(isinstance(k,str) and k for k in reads)):
        raise ValueError('expected nonempty evidence ids')
    return _fit(db,focus,role,limit,ceiling,lambda v:set(reads)-v['cards'].keys())


def complete_frame(db,focus,role,limit,ceiling):
    """Opt in to larger views only for declared observations and control groups."""
    def missing(v):
        h=v['header']
        absent=set()
        for group,field in (('controls','ids'),('observations','missing')):
            info=h.get(group)
            if info and not info['complete']:
                absent.update(info.get(field) or [group])
        return absent
    return _fit(db,focus,role,limit,ceiling,missing)


def _fit(db,focus,role,limit,ceiling,missing_ids):
    if type(limit)!=int or type(ceiling)!=int or not 1<=limit<=ceiling<=1000000:
        raise ValueError('invalid reading budgets')
    while True:
        try:
            v=frame(db,focus,role,limit)
        except FrameTooSmall:
            if limit==ceiling:
                raise
        else:
            missing=missing_ids(v)
            # Keep the same resolved task when the first call picked it automatically.
            if not focus:
                focus=v['header']['focus']
            if not missing:
                return v
            if limit==ceiling:
                raise ValueError('evidence unavailable to '+role+' at '+str(limit)+
                                 ' bytes: '+', '.join(sorted(missing)))
        limit=min(ceiling,2*limit)


def fuse(db, answers):
    """Rebuild each role view locally. Accept only evidence it actually saw."""
    merged = {}
    focus = None
    for a in answers:
        role = a['role']
        if role not in ROLES or role in merged or not a['focus'] or (focus and focus!=a['focus']):
            raise ValueError('duplicate role or mixed goals')
        focus = a['focus']
        live = frame(db,focus,role,a['limit'])
        if (not isinstance(a['reads'],list) or not a['reads'] or
                not all(isinstance(k,str) for k in a['reads'])):
            raise ValueError('empty or invalid reads '+role)
        if live['id']!=a['base']:
            # A concurrent unrelated claim may have displaced a card. The
            # original frame permits revalidation of just the declared read set.
            if 'view' not in a:
                raise ValueError('stale view '+role)
            view = a['view']
            verify(view)
            def stable(h):
                state = {k:v for k,v in h['agenda'].items() if k not in ('active','carried')}
                return dict(h,agenda=state)
            def current(k):
                if (k in view['header'].get('controls',{}).get('ids',[]) or
                        'measurement_base' in view['header'] and k.startswith('fact:')):
                    # A projected measurement is usable only in its exact scope.
                    return live['cards'].get(k)
                return evidence(db,k)
            if (view['id']!=a['base'] or stable(view['header'])!=stable(live['header'])
                    or any(k not in view['cards'] or view['cards'][k]!=current(k) for k in a['reads'])
                    or any(db.execute("select 1 from edge where rel='supersedes' and b=?",
                                      (k,)).fetchone() for k in a['reads'])):
                raise ValueError('stale view '+role)
        elif not set(a['reads'])<=live['cards'].keys():
            raise ValueError('evidence outside role '+role)
        if (a['grade'] not in ('灵感','数值','推过','证过') or
                any(not isinstance(a[k],str) or not a[k].strip() for k in ('say','next'))):
            raise ValueError('missing grade, result or next mutation')
        merged[role] = {k:a[k] for k in ('base','reads','grade','say','next')}
    if set(merged)!=ROLES.keys():
        raise ValueError('missing roles')
    common = set.intersection(*(set(a['reads']) for a in merged.values()))
    return dict(focus=focus, proposals=merged, shared=sorted(common), write='review in IL')
