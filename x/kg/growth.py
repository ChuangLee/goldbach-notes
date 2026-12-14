"""Typed, directed research moves. No inference and no path through a citation alone."""
from collections import defaultdict, Counter, deque
import json
from pathlib import PurePosixPath
import re


KINDS = ('translate', 'derive', 'test', 'break', 'repair', 'branch')


def validate(fid, steps):
    if not isinstance(steps, list):
        raise ValueError('expected steps array '+fid)
    seen=set()
    for s in steps:
        if not isinstance(s, dict) or not all(isinstance(s.get(k),str) and s[k].strip()
                                               for k in ('from','kind','move','guard')):
            raise ValueError('missing operation or guard '+fid)
        if s['kind'] not in KINDS or s['from']==fid or s['from'] in seen:
            raise ValueError('invalid kind, duplicate origin or self loop '+fid)
        seen.add(s['from'])
    return steps


def topic(location, owner):
    """Treat repetitions within one experiment or one source note as one witness."""
    path=PurePosixPath(location.split('#')[0])
    if len(path.parts)<2 or path.stem.lower() in ('readme','log','index','sources'):
        return None
    if path.parts[0]=='experiments':
        return path.parts[1]
    if path.parts[:2]==('x','il'):
        return path.stem
    if path.parts[:2]==('x','kg'):
        if path.stem.startswith('research-'):
            return path.stem[9:]
        return None
    if path.parts[:2]==('x','rev') and owner.startswith('rev:'):
        return owner
    if path.parts[0] in ('proofs','notes','codex-tasks') or path.parts[:3]==('x','ideas','notes'):
        return str(path)
    return None


def frontier(db):
    """Bibliographic leads only. Keep an exact pointer to every distinct topic."""
    grouped=defaultdict(dict)
    for work,at,owner in db.execute("""select work,location,owner from citation
          where not exists(select 1 from edge where b=work and rel='edition-of')
          order by work,location,owner"""):
        tag=topic(at,owner)
        if tag:
            grouped[work].setdefault(tag,at)
    pending=[]
    for work,refs in grouped.items():
        if len(refs)<2:continue
        row=db.execute('select body from node where id=?',(work,)).fetchone()
        key=json.loads(row[0])['key']
        # Generic search/listing URLs with many hits are not useful reading leads.
        if not (key.startswith(('arxiv:','doi:')) or re.search(r'\.pdf(?:\?|$)',key,re.I)):
            continue
        pending.append(dict(id=work,key=key,topics=len(refs),at=refs))
    return sorted(pending,key=lambda r:(-r['topics'],r['key']))


def entries(db,seeds):
    """Keep the start response short, with entry points into the path explorer."""
    starts=set(seeds)
    return [dict(seed=k,choices=n) for k,n in db.execute("""
        select a,count(*) from edge where rel like 'grow:%'
          and a not in (select b from edge where rel='supersedes')
          and b not in (select b from edge where rel='supersedes')
        group by a order by count(*) desc,a""") if k in starts]


def graph(db):
    """Keep only declared moves, excluding both endpoints of a retired step."""
    retired={r for r, in db.execute("select b from edge where rel='supersedes'")}
    facts={}
    moves=defaultdict(list)
    kinds=Counter()
    for fid,body in db.execute("select id,body from node where kind='knowledge' order by id"):
        if fid in retired:continue
        f=facts[fid]=json.loads(body)
        for step in f.get('steps',[]):
            if step['from'] in retired:continue
            moves[step['from']].append((fid,step))
            kinds[step['kind']]+=1
    return retired,facts,moves,kinds


def _check(db,retired,*keys):
    for key in keys:
        if key is not None and not db.execute("select 1 from node where id=?",(key,)).fetchone():
            raise ValueError('unknown node '+str(key))
        if key in retired:
            raise ValueError('superseded node, check prior '+key)


def _bfs(moves,start):
    """One predecessor for replay, all shortest path counts. Cycles never add length."""
    distance={start:0}
    ways={start:1}
    first={}
    todo=deque([start])
    while todo:
        k=todo.popleft()
        for dst,step in moves.get(k,()):
            if dst not in distance:
                distance[dst]=distance[k]+1
                first[dst]=(k,step)
                ways[dst]=0
                todo.append(dst)
            if distance[dst]==distance[k]+1:
                ways[dst]+=ways[k]
    return distance,ways,first


def _reverse(moves):
    back=defaultdict(list)
    for k,nexts in moves.items():
        for dst,step in nexts:
            back[dst].append((k,step))
    return back


def origins(db,goal,depth=None,limit=6):
    """Walk back to active sources. No invented source for a rootless cycle."""
    retired,_,moves,_=graph(db)
    _check(db,retired,goal)
    back=_reverse(moves)
    distances,ways,_=_bfs(back,goal)
    roots=sorted((d,k) for k,d in distances.items() if k not in back and k!=goal)
    shown=[dict(seed=k,distance=d,shortest=ways[k]) for d,k in roots
           if depth is None or d<=depth]
    return dict(goal=goal,ancestors=len(distances)-1,roots=len(roots),within_depth=len(shown),
                origins=shown[:limit],scope='只沿有效的研究操作回溯。选择起点后用 grow 起点 --to 终点查看逐步前提。')


def explore(db,seed=None,goal=None,depth=None,limit=6):
    if goal and not seed:
        raise ValueError('--to needs a starting node')
    retired,facts,moves,kinds=graph(db)
    if not seed:
        pending=frontier(db)
        return dict(active_facts=len(facts),steps=sum(kinds.values()),by_kind=dict(kinds),
                    origins=sorted(k for k in moves if k not in facts),
                    pending_works=len(pending),candidates=pending[:limit],
                    scope='同一来源跨两处以上，尚无阅读卡。按记录分组，待查是否同一操作。')
    _check(db,retired,seed,goal)
    if depth is None and goal is None:depth=16
    distances,ways,first=_bfs(moves,seed)
    visible={k for k,d in distances.items() if depth is None or d<=depth}

    def replay(k):
        steps=[]
        while k!=seed:
            f=facts[k]
            prev,step=first[k]
            steps.append(dict(step,to=k,relation=f['relation'],statement=f['statement'],
                              scope=f['scope'],sources=f['sources'],locator=f['locator']))
            k=prev
        return steps[::-1]

    info={}
    if goal:
        ends=[goal] if goal in visible else []
        status='found' if ends else ('depth_limit' if goal in distances else 'unreachable')
        shared=[]
        if ends:
            back,counts,_=_bfs(_reverse(moves),goal)
            # A node is on every shortest path iff the product of the number of
            # shortest prefixes and suffixes equals the total for this pair.
            shared=[k for k,d in distances.items() if k not in (seed,goal) and k in back
                    and d+back[k]==distances[goal] and ways[k]*counts[k]==ways[goal]]
        info=dict(status=status,distance=distances.get(goal),shortest=ways.get(goal,0),
                  shared_shortest=shared)
    else:
        ends=sorted(visible-{seed},key=lambda k:(bool(moves.get(k)),-distances[k],k))
    return dict(seed=seed,goal=goal,depth=depth,reached=len(visible)-1,**info,
                paths=[dict(end=k,steps=replay(k)) for k in ends[:limit]],
                scope='操作路线。每一步需逐项满足 guard，类比、线索和反例只供选题。')
