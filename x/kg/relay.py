"""Overlay surviving raw judgments without making them Horn premises."""
import json
from collections import Counter


def index(root, rev, node, link):
    def load(name):
        return json.loads((root/name).read_text(encoding='utf-8'))
    src = 'x/rev/adversary.json'
    world = load(src)
    name = world['id']
    node(name, 'adversary', world['name'], world, src)
    report = load('x/rev/proposed.json')
    proposed = {(p['round'],p['id']):p for p in report['proposed']}
    # The importer deliberately rewrites R19 and resolves an older homonym.
    aliases = load('x/rev/gen/X20/r19.json')
    files = sorted((root/'x/rev/gen').glob('*/nodes.jsonl'))
    files += sorted((root/'x/rev/gen').glob('*/graph.jsonl'))
    readings = []
    for path in files:
        group = path.parent.name
        for line, text in enumerate(path.read_text(encoding='utf-8').splitlines(),1):
            if not text.strip():
                continue
            row = json.loads(text)
            raw = row['id']
            prop = proposed.get((group,raw))
            if 'adv' not in row and not prop and group not in world['since']:
                continue
            label = row.get('adv','missing')
            if label not in ('passes','kills','blind','missing'):
                raise ValueError(f'{path}:{line} unknown adv {label}')
            dest = aliases.get(raw,{}).get('id',raw) if group=='R19' else raw
            target = rev.get(dest)
            if not target:
                state = 'unbuilt'
            elif target['stmt'] != row['stmt']:
                state = 'rewritten'
            elif prop and target['st']=='n':
                state = 'proposed'
            else:
                state = 'imported'
            key = 'adv:'+group+':'+raw
            readings.append(key)
            body = dict(raw=row, label=label, state=state, target='rev:'+dest,
                        report=prop, world=name)
            node(key, 'reading', f'{label} {state} {dest}', body,
                 str(path.relative_to(root))+'#L'+str(line))
            link(key, 'adv:'+label, name)
            if target:
                link(key, 'version-of' if state=='rewritten' else 'reads', 'rev:'+dest)
    duplicates = sorted(k for k,n in Counter(readings).items() if n>1)
    if duplicates:
        raise ValueError('duplicate adversary readings '+str(duplicates))


def status(db):
    data = {}
    for key, body in db.execute("select id,body from node where kind='reading' order by id"):
        row = json.loads(body)
        data[key] = [row['target'], row['label'], row['state']]
    return data
