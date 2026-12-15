"""Open-ended reading before selecting a question. Text stays at its address."""
from collections import defaultdict
from hashlib import blake2b
from pathlib import Path
import json
import re
import horizon
import reading
import terms


def key(turn, s):
    return blake2b((str(turn)+'|'+s).encode(),digest_size=8).digest()


def order(rows,turn):
    """Round robin across provenance groups, mixing both levels on a new turn."""
    buckets=defaultdict(list)
    for group,k in rows:
        buckets[group].append(k)
    groups=sorted(buckets,key=lambda g:key(turn,g))
    columns=[sorted(buckets[g],key=lambda k:key(turn,k)) for g in groups]
    for i in range(max(map(len,columns),default=0)):
        for col in columns:
            if i<len(col):
                yield col[i]


def text(obj):
    return obj if isinstance(obj,str) else terms.code(obj)


def passage(body,turn,source):
    """One whole paragraph, with its section and reversible source line.

    Keep long arguments in the archive. A passage is a historical quotation,
    and its selection has no influence on the state of the claim.
    """
    heading=''
    choices=[]
    for m in re.finditer(r'(?m)^(?![ \t]*$).+(?:\n(?![ \t]*$).+)*',body):
        block=m[0].strip()
        if block.startswith('#'):
            heading=block.splitlines()[0]
            continue
        if (not 52<=len(block.encode())<=820 or block.startswith(('```','|','[入口]'))
                or block.count('$$')%2):
            continue
        first=body.count('\n',0,m.start())+1
        choices.append((first,heading,block))
    if choices:
        return min(choices,key=lambda t:key(turn,source+'#'+str(t[0])))


def collect(db,turn):
    """No similarity query, no assigned task, no empirical score."""
    stream=defaultdict(list)
    lines={}
    branches=terms.evaluate(db,'term:branches')['value']
    root=terms.evaluate(db,'term:root')['value']
    active={a for r in root for a in r}
    agenda={b:[r for r in rows if r] for b,rows in branches.items() if rows}
    leaf=defaultdict(list)
    for b,rows in agenda.items():
        for atom in sorted(set(v for r in rows for v in r)&active):
            leaf['rev:'+atom[2:]].append(b)
    def put(lane,group,*values):
        stream[lane].append((str(group),k))
        label=terms.code(k) if any(c.isspace() for c in k) else k
        lines[k]=' '.join([label,*[text(v).replace('\n',' ') for v in values if v is not None]])
    for k,kind,body,path in db.execute("select id,kind,body,path from node where kind in "
             "('reverse','adversary','method','law','card','coord','knowledge','paper','il',"
             "'instrument','procedure','equality','finding','hypothesis','upstream-track',"
             "'source','proof','note','memo','event','certificate','handoff') order by id"):
        if kind in ('proof','note','memo'):
            pick=passage(body,turn,k)
            if pick:
                first,heading,block=pick
                put('passage',kind,'excerpt L'+str(first),heading,block)
            continue
        if kind=='source':
            put('source',k[4:5],body)
            continue
        if kind=='il':
            name=Path(path.split('#')[0]).stem
            if name=='state' and body.startswith('~ $'):
                # Alias declarations are not outcome rows.
                continue
            put('fail' if body.startswith('x ') or '| outcome:miss' in body else 'il',name,body)
            continue
        if kind=='hypothesis':
            put('raw',k,body)
            continue
        d=json.loads(body)
        if kind=='reverse':
            if k in leaf:
                put('route',leaf[k][0],d['st'],d['g'],d['stmt'])
            elif d['st']=='n':
                put('outside',d['src'],d['st'],d['g'],d.get('adv'),d['stmt'])
            else:
                put('tree',d['st'],d['st'],d['g'],d['stmt'])
        elif kind=='adversary':
            put('world',k,d['def'],d['respects'],d['breaks'])
        elif kind=='knowledge':
            lane='limit' if d['relation'] in ('boundary','rejected') else 'claim'
            put(lane,d['survey'],d['grade'],d['relation'],d['statement'],'|',d['scope'])
        elif kind=='card':
            put('card',k[0],d['grade'],d['claim'],'|',d['boundary'],'→',d['next'])
        elif kind=='coord':
            put('worlds',d['cls'],d.get('form') or d.get('note') or d.get('made') or d['cls'],
                {a:d[a] for a in ('real','fake','price','same','why') if a in d})
        elif kind=='method':
            put('method',k,d['op'],'→',d['got'])
        elif kind=='law':
            put('law',d['kind'],d['g'],d['law'])
        elif kind=='equality':
            put('eq',k,d['eq'])
        elif kind=='procedure':
            put('run',k.split('-')[0],d['signature'],d['scope'],d['body'])
        elif kind=='instrument':
            put('tool',k.split('-')[0],d['from'],'→',d['does'])
        elif kind=='paper':
            if d['access']!='secondary':
                put('paper',k.split('-')[0],d['access'],d['borrow'],'|',d['gap'])
        elif kind=='finding':
            put('old',d['kind'],d['cls'],d['node'],d['read'])
        elif kind=='upstream-track':
            put('external',k,d['title'],d['feeds'],dict(closed=d['closed'],refuted=d['refuted'],n=d['n']))
        elif kind=='event':
            put('history',d['event'],d['id'],d['event'],d['evidence'],d['reason'])
        elif kind=='certificate':
            put('case',k.split('-')[0],d['title'],d['scope'],d['src'])
        elif kind=='handoff':
            put('handoff',d['leaf'],d['leaf'],d['stmt'])
    for t in horizon.turns(db):
        k=t[0]
        put('turn',t[3]['at'],t[3],t[4],t[5],t[6])
    # Orders do not depend on task ranks or on the caller's draft.
    streams={k:list(order(rows,turn)) for k,rows in stream.items()}
    return root,agenda,streams,lines


def companions(db):
    """Read historical changes of direction alongside the affected claims.

    Only follow a turn from its evidence. Following evidence from the turn
    would silently join unrelated projects through old experiments.
    """
    links=reading.exclusions(db)
    for t in horizon.turns(db):
        for source in t[6]:
            links[source].append(['reconsider',t[0]])
    return links


def render(db,budget=32000,turn=None,skip=()):
    if turn is None:
        last=db.execute("select id from node where kind='bus' order by rowid desc limit 1").fetchone()
        turn=int(last[0].split(':')[-1]) if last else 0
    root,agenda,streams,lines=collect(db,turn)
    links=companions(db)
    seen=set(skip)-{'rev:R0','world:MF'}
    unknown=seen-lines.keys()
    if unknown:
        raise ValueError('unknown open row '+min(unknown))
    output=[]
    def add(s):
        nonlocal budget
        n=len(s.encode())+1
        if n>budget:
            return False
        budget-=n
        output.append(s)
        return True
    def put(k):
        if k in seen:
            return
        # A change is an observation, not necessarily a refutation. Keep links
        # to replies even when an excerpt would otherwise hide them.
        follow=reading.related(links,[k])
        extra=list(dict.fromkeys(v for a,r,v in follow if v not in seen and v!=k))
        fields=[lines[k]]
        if follow:
            fields.append('↳'+terms.code(follow))
        fields.extend(lines.get(v,v) for v in extra)
        if add('\n'.join(fields)):
            seen.update([k,*extra])
    if not add('#'+terms.code(dict(turn=turn,root='rev:R0',routes=len(root),
            expand='think get ID --raw | think run term:root | think open --turn N',
            rows='rev: state then grade. ← one route under current assumptions. ↳ updates. No priority order.'))):
        raise ValueError('open header exceeds budget')
    put('rev:R0')
    put('world:MF')
    chart=' '.join(b[4:]+'×'+str(len(v)) for b,v in agenda.items())
    if 'world:MF' not in seen or 'rev:R0' not in seen or not add('term:branches '+chart):
        raise ValueError('open needs room for the goal, world and branch index')
    if budget>=20000:
        add('term:root '+terms.code(root))
    # At larger budgets keep full formulas from distinct live branches in view.
    for b in sorted(agenda,key=lambda b:key(turn,b)):
        if budget<10000:
            break
        rows=agenda[b]
        selected=min(rows,key=lambda r:key(turn,terms.code(r)))
        if add('← '+b+' '+' & '.join(selected)):
            for v in selected:
                name='rev:'+v[2:]
                if name in lines:
                    put(name)
    lanes=sorted(streams,key=lambda k:key(turn,k))
    for i in range(max(map(len,streams.values()))):
        for lane in lanes:
            if i<len(streams[lane]):
                k=streams[lane][i]
                if len(lines[k].encode())<=budget:
                    put(k)
        if budget<24:
            break
    return '\n'.join(output)+'\n'
