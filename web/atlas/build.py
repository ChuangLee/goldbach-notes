#!/usr/bin/env python3
"""Export the complete local research index; no experiments or remote code run.

Run from any directory: python3 web/atlas/build.py
Preview only this directory: python3 -m http.server 8765 --bind 127.0.0.1 --directory web/atlas
"""
import hashlib
import json
import re
import subprocess
import sys
from collections import Counter
from datetime import datetime
from pathlib import Path
from zoneinfo import ZoneInfo

HERE = Path(__file__).resolve().parent
ROOT = HERE.parents[1]
sys.path.insert(0, str(ROOT / 'x/kg'))
import atlas


def command(*args):
    return subprocess.check_output(args, cwd=ROOT, text=True).strip()


def parse(body):
    try:
        return json.loads(body)
    except (ValueError, TypeError):
        return body


def main():
    db = atlas.connect()
    nodes = [dict(zip(('id', 'kind', 'title', 'body', 'path'), row))
             for row in db.execute('select id,kind,title,body,path from node order by id')]
    for node in nodes:
        node['body'] = parse(node['body'])
    edges = [list(row) for row in db.execute('select a,rel,b from edge order by a,rel,b')]
    index = {n['id']: n for n in nodes}
    base_count = len(nodes)
    # Include new X-round documents, even before their research summaries enter KG.
    for path in sorted(ROOT.glob('experiments/X*/*.md')):
        rel = path.relative_to(ROOT).as_posix()
        key = 'doc:' + rel
        text = path.read_text()
        n = dict(id=key, kind='document', title=text.splitlines()[0].lstrip('# ').strip(),
                 body=text, path=rel)
        nodes.append(n)
        index[key] = n
        round_id = path.parent.name
        for dest in ('kg:research-' + round_id, round_id):
            if dest in index:
                edges.append([key, 'document-of', dest])
    ranks = json.loads((HERE / 'rankings.json').read_text())
    paths = {n['path'].split('#')[0] for n in nodes if not n['path'].startswith('https://')}
    paths |= {path for r in ranks['paths'] for path in r['sources']}
    paths |= {'x/kg/model.json', 'x/rev/spec.json', 'x/rev/cuts.jsonl', 'x/rev/adversary.json',
              'CLAUDE.md', 'AGENTS.md', 'notes/log.md', 'web/atlas/rankings.json'}
    manifest = []
    files = {}
    for path in sorted(paths):
        p = ROOT / path
        if p.is_file() and not any(part.startswith('.') for part in Path(path).parts):
            content = p.read_bytes()
            manifest.append(dict(path=path, bytes=len(content), sha256=hashlib.sha256(content).hexdigest()))
            try:
                files[path] = content.decode('utf-8')
            except UnicodeDecodeError:
                pass
    all_ids = set(index)
    dangling = [e for e in edges if e[0] not in all_ids or e[2] not in all_ids]
    assert not dangling, dangling[:3]
    assert len(nodes) == len(all_ids), 'Duplicate IDs'
    assert [r['rank'] for r in ranks['paths']] == list(range(1, 11))
    for r in ranks['paths']:
        for key in r['nodes']:
            assert key in index, (r['rank'], key)
        for p in r['sources']:
            assert (ROOT / p).is_file(), (r['rank'], p)
    cuts = [json.loads(line) for line in (ROOT / 'x/rev/cuts.jsonl').read_text().splitlines() if line.strip()]
    latest = max(c[0] for c in cuts)
    tree = [n for n in nodes if n['kind'] == 'reverse']
    for n in tree:
        assert all('rev:' + p in index for p in n['body']['parents'])
    # Observe is invoked through its documented CLI to keep model semantics intact.
    global_view = json.loads(command(sys.executable, 'x/kg', 'observe'))
    pulse = json.loads(command(sys.executable, 'x/kg', 'pulse'))
    source_hash = hashlib.sha256(json.dumps(manifest, sort_keys=True).encode()).hexdigest()
    report = dict(
        built_at=datetime.now(ZoneInfo('Asia/Shanghai')).isoformat(timespec='seconds'),
        timezone='Asia/Shanghai', revision=command('git', 'rev-parse', 'HEAD'),
        branch=command('git', 'branch', '--show-current'),
        dirty=bool(command('git', 'status', '--porcelain')),
        source_hash=source_hash, index_hash=db.execute('select hash from meta').fetchone()[0],
        base_nodes=base_count, nodes=len(nodes), edges=len(edges), tree_nodes=len(tree),
        tree_round=latest, cuts=len([c for c in cuts if c[0] == latest]),
        kinds=dict(Counter(n['kind'] for n in nodes)),
        relations=dict(Counter(e[1] for e in edges)),
        scope='完整 atlas 索引的全部节点、全部关系、完整原文；补入 experiments/X*/*.md。索引直接指向的文本源文件随快照保存；原始大数组与其他代码留在仓库。',
    )
    out = dict(meta=report, nodes=nodes, edges=edges, rankings=ranks,
               cuts=[c for c in cuts if c[0] == latest], observe=global_view,
               agenda=pulse['header']['agenda'], manifest=manifest, files=files)
    assert db.execute('select hash from meta').fetchone()[0] == atlas.digest(), '研究源在导出期间更新，请重新运行 build.py'
    data = json.dumps(out, ensure_ascii=False, separators=(',', ':')).replace('</', '<\\/')
    (HERE / 'data.js').write_text('window.ATLAS_DATA=' + data + ';\n')
    (HERE / 'snapshot.json').write_text(json.dumps(report, ensure_ascii=False, indent=2) + '\n')
    # A portable, self-contained copy, with exactly the same data and interface.
    html = (HERE / 'index.html').read_text()
    html = html.replace('<link rel="stylesheet" href="style.css">', '<style>' + (HERE / 'style.css').read_text() + '</style>')
    html = html.replace('<script src="data.js"></script>', '<script>' + 'window.ATLAS_DATA=' + data + ';' + '</script>')
    html = html.replace('<script src="app.js"></script>', '<script>' + (HERE / 'app.js').read_text() + '</script>')
    (HERE / 'atlas-standalone.html').write_text(html)
    print(json.dumps(report, ensure_ascii=False, indent=2))


if __name__ == '__main__':
    main()
