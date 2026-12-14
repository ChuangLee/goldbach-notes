"""Replay old and unified selection on identical pre-change costs. No tuning."""
from contextlib import closing
import json
from pathlib import Path
import sys

ROOT = Path(sys.argv[1]) if __name__=='__main__' and len(sys.argv)>1 else Path(__file__).resolve().parents[2]
sys.path.insert(0,str(ROOT/'x/kg'))
import atlas, memory, measure, pulse


def scan(db):
    obs = dict(measure.active(db))
    out = {}
    for name in sorted(pulse.tasks_at(db)):
        for role in ['lead',*pulse.ROLES]:
            h,order,direct = pulse.layout(db,name,role)
            if any(k in obs for k in direct):
                continue  # already on memory.POLICY
            controls = memory.controls(db,h['focus'],direct)
            if controls:
                h['controls'] = controls
            spec = memory.request(h,order,direct,[])
            g = spec['groups']
            needed = set(g['core']+g['move']+g['tool']+controls)
            costs = {k:memory.cost(k,pulse.evidence(db,k))
                     for k in dict.fromkeys(order+sum(g.values(),[])+controls)}
            def score(policy):
                header,keys = memory.choose(spec,costs.__getitem__,policy)
                n = memory.size(memory.envelope(header,{}))+sum(costs[k] for k in keys)-bool(keys)
                assert n<=h['limit']
                return [int(needed<=set(keys)),int(set(g['role'])<=set(keys)),
                        sum(k.startswith('fact:') for k in keys),n]
            out[name+'/'+role] = [score('legacy'),score(memory.POLICY)]
    return dict(frames=len(out),fields=['required','role','facts','bytes'],
                totals=[list(map(sum,zip(*(v[i] for v in out.values())))) for i in (0,1)],
                regressions=[k for k,(a,b) in out.items() if a[0]>b[0] or a[1]>b[1]],
                changes={k:[a,b] for k,(a,b) in out.items() if a!=b})


if __name__=='__main__':
    with closing(atlas.connect()) as db:
        print(json.dumps(scan(db),ensure_ascii=False,separators=(',',':')))
