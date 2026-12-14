"""Measure live packets. Timings and git hashes stay out of the replay data."""
from contextlib import closing
from pathlib import Path
import sys

HERE = Path(__file__).resolve().parent
sys.path.insert(0,str(HERE.parents[1]/'x/kg'))
import atlas
import pulse
from research import portfolio


def size(x):
    return len(pulse.encode(x).encode('utf-8'))+1


def measure():
    baseline = pulse.load(HERE/'baseline.json')
    old = sum(r[1] for r in baseline['commands'])
    board = portfolio()
    report = {}
    with closing(atlas.connect()) as db:
        for name,task in board.items():
            f = pulse.frame(db,name)
            h,c = f['header'],f['cards']
            assert size(f)<=h['limit']
            assert h['target']==task['target'] and h['state']==task['state']
            assert h['stop']==task['stop'] and h['success']==task['success']
            assert task['target'] in c and h['world'] in c
            assert pulse.apply(f,pulse.delta(f,f))==f
            report[name]=[size(f),len(c),sum(k.startswith('fact:') for k in c)]
        default = pulse.frame(db)
        narrow = pulse.frame(db,default['header']['focus'],limit=3072)
        diff = pulse.delta(default,narrow)
        assert pulse.apply(default,diff)==narrow
    return dict(baseline=old, live=default['header']['agenda']['live'],
                lead=size(default),idle=size(pulse.delta(default,default)),
                narrow=size(narrow),patch=size(diff),tasks=len(board),
                maximum=max(r[0] for r in report.values()),
                fields=['bytes','cards','facts'], frames=report)


if __name__=='__main__':
    print(pulse.encode(measure()))
