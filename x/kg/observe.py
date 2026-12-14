"""Survey open premises. Keep deletion, predictions and Horn implications separate."""
import io
import json
import subprocess
import tarfile
from collections import Counter
from functools import lru_cache

import atlas
from logic import Context
from lens import scan, trials


def snapshot(revision=None):
    """Read *data only*. No checkout, old Python imports, present-day edges or answers."""
    required = ['x/kg/model.json', 'x/rev/tree.jsonl', 'x/rev/cuts.jsonl',
                'x/kg/projects.jsonl', 'x/kg/events.jsonl', 'x/bus.jsonl']
    if revision:
        def git(*args):
            return subprocess.check_output(['git', *args], cwd=atlas.ROOT, stderr=subprocess.PIPE)
        try:
            sha = git('rev-parse', '--verify', '--end-of-options',
                      revision + '^{commit}').decode().strip()
            raw = git('archive', sha, *required, 'x/il/*.il')
        except subprocess.CalledProcessError as exc:
            raise ValueError('需要含图谱、任务和 IL 的本地 Git 快照 ' + revision) from exc
        with tarfile.open(fileobj=io.BytesIO(raw), mode='r:') as archive:
            files = {p.name: archive.extractfile(p).read().decode()
                     for p in archive if p.isfile()}
    else:
        sha = 'working-tree'
        files = {path: atlas.read(path) for path in required}
        files.update({str(p.relative_to(atlas.ROOT)): p.read_text(encoding='utf-8')
                      for p in sorted(atlas.ROOT.glob('x/il/*.il'))})
    def rows(path):
        return [json.loads(line) for line in files[path].splitlines() if line.strip()]
    model, tree, cuts, projects, events, bus = required
    data = json.loads(files[model]), {r['id']: r for r in rows(tree)}, rows(cuts)
    return (sha, data, rows(projects), rows(events), rows(bus),
            {p: text for p, text in files.items() if p.endswith('.il')})


def certificates(routes):
    """Exact packing and hitting witnesses. Split independent components first."""
    routes = tuple(routes)
    @lru_cache(None)
    def solve(block):
        if not block:
            return (), ()
        comp = {min(block)}
        pool = set(routes[min(block)])
        for _ in range(len(block)):
            prev = len(comp)
            for i in block - comp:
                if routes[i] & pool:
                    comp.add(i)
                    pool.update(routes[i])
            if len(comp) == prev:
                break
        if comp != block:
            a, b = solve(frozenset(comp))
            c, d = solve(block - comp)
            return a + c, b + d
        if len(block) == 1:
            i = min(block)
            return (i,), (min(routes[i]),)
        # Every packing contains a chosen route or omits it. Every transversal
        # must hit the shortest route with at least one of its own atoms.
        i = min(block, key=lambda j: (len(routes[j]), j))
        rest = frozenset(j for j in block if routes[i].isdisjoint(routes[j]))
        pack = max((i,) + solve(rest)[0], solve(block - {i})[0], key=len)
        hit = min(((atom,) + solve(frozenset(j for j in block if atom not in routes[j]))[1]
                   for atom in sorted(routes[i])), key=len)
        return pack, hit
    if any(not r for r in routes):
        return [], None  # Active goal, no open premise can block it.
    ids, hit = solve(frozenset(range(len(routes))))
    return [sorted(routes[i]) for i in ids], sorted(hit)


def survey(ctx, goal, without=(), limit=3):
    incoming = ctx.missing(goal)
    denied = set(without)
    unknown = denied - {x for r in incoming for x in r}
    if unknown:
        raise ValueError('目标没有这些待补前提 ' + str(sorted(unknown)))
    routes = [s for s in incoming if not s & denied]
    packing, cut = certificates(routes)
    counts = Counter(x for r in routes for x in r)
    common = sorted(counts, key=lambda x: (-counts[x], x))
    pivot = common[0] if common else None
    escape = [sorted(r) for r in routes if pivot and pivot not in r]
    return dict(goal=goal, before=len(incoming), without=sorted(denied),
                paths=len(routes), active=bool(routes and not routes[0]),
                top=[[x, counts[x]] for x in common[:limit]],
                packing=packing, hit=cut, avoid=pivot, escapes=len(escape),
                samples=[sorted(x) for x in routes[:limit]], alternatives=escape[:limit])


def priority_map(ctx, tasks, without=()):
    """Credit only explicit open obligations shared by surviving root supports."""
    root = [r for r in ctx.missing('rev:R0') if not r.intersection(without)]
    freq = Counter(x for r in root for x in r)
    evidence = {}
    for task in tasks:
        atoms = {x for x in [task['target'], *task['uses']] if x.startswith('rev:')}
        leaves = {x for x in freq if 'rev:' + x.split(':', 1)[-1] in atoms}
        top = sorted(leaves, key=lambda x: (-freq[x], x))
        if top:
            evidence[task['id']] = [top[0], freq[top[0]]]
    return evidence


def observe(goal='rev:R0', without=(), at=None, limit=3, seed=None, worlds=(), assume=()):
    from research import portfolio
    sha, data, projects, events, bus, files = snapshot(at)
    ctx = Context(*data, worlds=worlds, assume=assume)
    if ctx.conflicts:
        return dict(snapshot=sha, status='inconsistent', conflicts=ctx.conflicts)
    tasks = list(portfolio(events, projects).values())
    rows = survey(ctx, goal, without, limit)
    report = scan(files, tasks, bus, seed, limit)
    # Do not count tasks as independent votes. Try selecting without the
    # most reused premise, and expose work the open portfolio never names.
    ready = [t for t in tasks if t['state'] == 'open']
    block = set(without) | ({rows['avoid']} if rows['avoid'] else set())
    references = {ref for t in ready for ref in [t['target'], *t['uses']]}
    uncovered = Counter(x for r in ctx.missing(goal) if not r.intersection(without)
                        for x in r if 'rev:' + x.split(':',1)[-1] not in references)
    bias = dict(unassigned=sorted(uncovered.items(), key=lambda x:(-x[1],x[0]))[:limit],
                root_priority=priority_map(ctx,ready,without),
                root_priority_without_first=priority_map(ctx,ready,block),
                same_lane=Counter(t['lane'] for t in ready))
    finite = trials(report['actions'])
    # Surface complementary operations even when their claims share no words.
    # These anchors explain which vocabulary enabled a trial, not a theorem.
    cross = []
    for failure in finite['orders']:
        pair = [report['actions'][op] for op in failure['order']]
        names = {name for name, _ in pair}
        if len(names) == 2 and (not seed or seed in names):
            cross.append(dict(anchors=pair, **failure))
    finite['cross'] = cross
    return dict(bias=bias, snapshot=sha, tree_round=max(c[0] for c in data[2]),
                scope=dict(worlds=worlds or ['project'], assume=sorted(assume)),
                routes=rows, hypotheses=report, finite=finite)


def brief(db, task, limit):
    """Bound the startup context, even when the root has many routes."""
    goal = db.execute("select b from edge where a=? and rel='proposes' "
                      "and b like 'rev:%' order by b limit 1", (task['target'],)).fetchone()
    target = task['target']
    root = goal[0] if goal else target if target.startswith('rev:') else 'rev:R0'
    # Necessary-side diagnostics point back to the family under inspection.
    # Their parent edge is never added to the Horn program.
    row = db.execute("select body from node where kind='reverse' and id=?",(root,)).fetchone()
    if row:
        branch = json.loads(row[0])
        if branch['st']=='n' and len(branch['parents'])==1:
            root = 'rev:' + branch['parents'][0]
    diagnostics = [name for name,body in db.execute(
        "select n.id,n.body from edge e join node n on n.id=e.a "
        "where e.rel='parent' and e.b=? and n.kind='reverse' order by n.id",(root,))
        if json.loads(body)['st']=='n']
    diagnostics.sort(key=lambda key: (key != target, key not in task['uses'], key))
    seed = next((k for k in [target, *reversed(task['uses'])]
                 if (atlas.ROOT/'x/il'/(k+'.il')).is_file()), None)
    report = observe(root, seed=seed, limit=min(limit, 3))
    if report.get('status') == 'inconsistent':
        return report
    routes = report['routes']
    ideas = report['hypotheses']
    counter = report['bias']['root_priority_without_first']
    after = sorted(counter, key=lambda k: (-counter[k][1],k))
    bypass = next((k for k in after if k != task['id']), None)
    return dict(goal=routes['goal'], diagnostics=diagnostics[:limit],
                paths=routes['paths'], disjoint=len(routes['packing']),
                other_root_focus=[bypass,counter[bypass]] if bypass and routes['avoid'] else None,
                order_trial=report['finite']['cross'][:1],
                watch=routes['top'], without_first=routes['escapes'],
                unassigned=report['bias']['unassigned'],
                alternative=routes['alternatives'][:1], contacts=ideas['contacts'][:1],
                contest=ideas['contests'][-1:], revisit=ideas['revisit'][:1],
                collision=report['finite'].get('pooled_collision') if seed in
                {v[0] for k,v in ideas['actions'].items() if k in ('mark','degree','sf')} else None)
