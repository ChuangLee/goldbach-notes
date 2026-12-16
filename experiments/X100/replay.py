"""Run finite checks in isolation and compare JSON structures, not timings."""
from pathlib import Path
from subprocess import check_output
import json
import sys
import difflib


def replay():
    base=Path(__file__).resolve().parent
    files=['check_contraction','check_smooth','check_prefix','moment/probe',
           'moment/gip','independent/entropy_probe','independent/ramified_probe',
           'independent/anchor_crt','independent/unit_lift','inverse/certificate','inverse/finite','inverse/intersection',
           'inverse/predicate']
    for name in files:
        entry=base/(name+'.py')
        expected=entry.with_name({'probe':'witnesses'}.get(entry.stem,entry.stem.removeprefix('check_'))+'.json')
        data=check_output([sys.executable,'-B',entry.name],cwd=entry.parent)
        goal=json.loads(expected.read_text())
        result=json.loads(data)
        if result!=goal:
            fmt=lambda x:json.dumps(x,sort_keys=True,indent=2,ensure_ascii=False).splitlines()
            raise ValueError('\n'.join(list(difflib.unified_diff(fmt(goal),fmt(result)))[:50]))
        print(f'OK  {name}',flush=True)
    print(f'OK  {len(files)} checks')


if __name__=='__main__':
    replay()
