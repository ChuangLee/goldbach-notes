"""Measure retrieval on the same old surveys, and working memory on the same tasks."""
import argparse
from collections import defaultdict
from contextlib import closing
import hashlib
import json
from pathlib import Path
import sys

HERE = Path(__file__).resolve().parent
ROOT = HERE.parents[1]
if __name__=='__main__':
    parser = argparse.ArgumentParser(description=__doc__)
    mode = parser.add_mutually_exclusive_group()
    mode.add_argument('--freeze',type=Path,metavar='BASELINE_ARCHIVE')
    mode.add_argument('--live',action='store_true',help='all current surveys and tasks')
    args = parser.parse_args()
    ROOT = args.freeze or ROOT
sys.path.insert(0,str(ROOT/'x/kg'))
import atlas, memory, prior, pulse, reuse


def scan(db, frozen=None):
    sheets = sorted(k for k, in db.execute("select id from node where kind='survey'"))
    tasks = sorted(pulse.tasks_at(db))
    if frozen:
        sheets,tasks = frozen['sheets'],frozen['tasks']
    records = {}
    for k,body in db.execute("select id,body from node where kind='knowledge' order by id"):
        f = json.loads(body)
        if f['survey'] in sheets:
            records[k] = f
    # Even a single switched source or altered guard invalidates a before/after comparison.
    original = {k:{field:sorted(v) if field=='sources' else v for field,v in r.items()
                   if field not in ('grade','basis','form')} for k,r in records.items()}
    fingerprint = hashlib.sha256(pulse.encode(original).encode()).hexdigest()
    maps = {k:r['map'] for k,r in records.items() if r.get('map')}
    ret = dict(prior=0, brief=0, state=0, reuse=0, pulse=0)
    for k,m in maps.items():
        for method,rows in (('prior', prior.lookup(db,k,1)['facts']),
                            ('brief', prior.brief(db,dict(target=k,uses=[]),1)['facts'])):
            ret[method] += any(f['id']==k and f.get('map')==m for f in rows)
        ret['state'] += memory.state(db,k)['cards'][k].get('map')==m
        ret['reuse'] += reuse.batch(db,[k],1)['facts'][k].get('map')==m
        ret['pulse'] += m in pulse.evidence(db,k)[2]
    by_il = defaultdict(set)
    for k,r in records.items():
        for src in r['sources']:
            if src.startswith('il:'):
                by_il[src].add(k)
    missed = {}
    for src,fs in sorted(by_il.items()):
        hits = {f['id'] for f in prior.lookup(db,src,5)['facts']}
        if fs-hits:
            missed[src] = sorted(fs-hits)
    total = sum(map(len,by_il.values()))
    frames = {}
    for task in tasks:
        obs = memory.state(db,task)['header']['observations']
        for role in ['lead',*pulse.ROLES]:
            view = pulse.frame(db,task,role)
            pulse.verify(view)
            assert memory.size(view)<=view['header']['limit']
            h,order,keys = pulse.layout(db,task,role)
            groups = memory.request(h,order,keys,obs)['groups']
            need = {k for a in ('core','move','read','tool') for k in groups[a]}
            frames[task+'/'+role] = [memory.size(view),sorted(need-view['cards'].keys())]
    out = dict(sha256=fingerprint,sheets=sheets,tasks=tasks,facts=len(records),maps=len(maps),retained=ret,
               il=len(by_il),pairs=total,top5=total-sum(map(len,missed.values())),
               missed=missed,frames=frames,bytes=sum(v[0] for v in frames.values()),
               complete=sum(not v[1] for v in frames.values()))
    if frozen:
        assert fingerprint==frozen['sha256']
        assert len(records)==frozen['facts'] and total==frozen['pairs']
        assert set(ret.values())=={len(maps)} and out['top5']==total
        assert all(set(v[1])<=set(frozen['frames'][k][1]) for k,v in frames.items())
    return out


if __name__=='__main__':
    if not __debug__:
        raise SystemExit('run with assertions enabled')
    baseline = None if args.freeze or args.live else json.loads((HERE/'before.json').read_text())
    with closing(atlas.connect()) as db:
        result = scan(db,baseline)
        if args.live:
            for field in ('frames','tasks','sheets'):
                result[field] = len(result[field])
        print(pulse.encode(result))
