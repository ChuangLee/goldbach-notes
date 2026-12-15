"""Compress the graph immediately before X41. Run from the repository."""
import json
from collections import Counter
from pathlib import Path
import subprocess
import sys
import tempfile


SNAPSHOT = "08d3b402495501a8546002ecdc994fe17ba99f5d"


def compress(root):
    sys.path.insert(0, str(root/'x/kg'))
    import atlas
    db = atlas.connect()
    groups = {i:k for i,k in db.execute("select id,kind from node")}
    flows = Counter()
    conditions = {}
    for a,r,b in db.execute("select a,rel,b from edge order by a,rel,b"):
        flows[(groups[a],r,groups[b])] += 1
        if groups[a]=='candidate' and r=='open':
            conditions.setdefault(a.split(':')[1],[]).append(b.removeprefix('rev:'))
    result = dict(commit=SNAPSHOT, nodes=len(groups), edges=sum(flows.values()),
                  counts=dict(sorted(Counter(groups.values()).items())),
                  adjacency=[[a,r,b,n] for (a,r,b),n in sorted(flows.items())],
                  routes=conditions, ports=atlas.records('x/kg/ports.jsonl'))
    for kind in ('reverse','card','law','project','survey','proof','upstream-track'):
        out = {}
        for i,t,b in db.execute("select id,title,body from node where kind=? order by id",(kind,)):
            if kind=='law':
                t = json.loads(b)['law']
            if kind=='reverse':
                row = json.loads(b)
                t = row['st']+' '+row['stmt']
            if not isinstance(t,str):
                t = json.dumps(t,sort_keys=True,ensure_ascii=False,separators=(',',':'))
            t = ' '.join(t.split())
            out[i] = t if len(t)<=78 else t[:77]+'…'
        result[kind] = out
    db.close()
    assert len(conditions)==79 and len(result['reverse'])==436
    return result


if __name__=='__main__':
    with tempfile.TemporaryDirectory() as folder:
        folder=Path(folder)
        with (folder/'snapshot.tar').open('wb') as tar:
            subprocess.run(['git','archive',SNAPSHOT],stdout=tar,check=True)
        subprocess.run(['tar','-xf',str(folder/'snapshot.tar'),'-C',str(folder)],check=True)
        print(json.dumps(compress(folder),ensure_ascii=False,separators=(',',':')))
