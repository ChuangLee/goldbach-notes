"""Replay IL retrieval from the parent of each change. Read Git data only."""
import json
from pathlib import Path
import subprocess
import sys

ROOT = Path(__file__).resolve().parents[2]
sys.path.insert(0, str(ROOT/'x/kg'))
import atlas
import observe
from recall import Memory

BASE = 'b514ad6'
PARSER = atlas.il_parser()


def git(*args):
    return subprocess.check_output(['git', *args], cwd=ROOT, text=True)


def parse(files):
    for name, body in sorted(files.items()):
        for n, line in enumerate(body.splitlines(), 1):
            if line and line[0] in PARSER.G - {'#'}:
                yield dict(PARSER.parse(line), file=Path(name).name, n=n)


def trials(span):
    revisions = git('log','--reverse','--format=%H',span,'--','x/il/*.il')
    for rev in revisions.splitlines():
        *_, bus, before = observe.snapshot(rev+'^')
        *_, after = observe.snapshot(rev)
        graph = PARSER.graph(list(parse(before)))
        memory = Memory(graph, bus)
        new = [r for r in parse(after) if 'il:'+r['id'] not in memory.rows]
        for row in new:
            targets = {'il:'+t for k in ('via','re','was') for t in row['kv'].get(k,'').split()}
            targets &= memory.rows.keys()
            if targets:
                yield rev[:7], memory, row, targets, [p['claim'] for p in new if p['file']==row['file'] and p is not row]


def replay(fresh=False):
    methods = ('overlap', 'idf', 'context', 'anchored', 'live')
    log = []
    span = 'fec8f3f^..fec8f3f' if fresh else 'be4cc7e^..'+BASE
    for rev, memory, r, targets, peers in trials(span):
        ranks = {}
        for method in methods:
            order = memory.rank(r['claim'], method, peers, r['file'][:-3])
            ranks[method] = [order.index(t)+1 if t in order else None for t in sorted(targets)]
        log.append(dict(rev=rev, query=r['id'], targets=sorted(targets), ranks=ranks))
    def score(data):
        return {name:[sum(any(x and x<=k for x in r['ranks'][name]) for r in data)
                      for k in (1,5,10)] for name in methods}
    if fresh:
        return dict(base='fec8f3f', rows=len(log), hits=score(log), records=log)
    end=next(i for i,r in enumerate(log) if r['rev']=='9a8d89b')
    return dict(base=BASE, rows=len(log), split=end, first_late=log[end]['rev'],
                dev=score(log[:end]),test=score(log[end:]),
                hits=score(log), records=log)


if __name__ == '__main__':
    print(json.dumps(replay('--m58' in sys.argv), ensure_ascii=False, separators=(',',':')))
