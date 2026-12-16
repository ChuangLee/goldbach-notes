#!/usr/bin/env python3
"""Run from anywhere. --full repeats the finest integrals. No optimization package needed."""
import json
import os
from pathlib import Path
import subprocess
import sys
import tempfile

def main(full):
    if not __debug__:raise SystemExit('Run without -O')
    path=Path(__file__).resolve().parent
    def run(*args):
        return subprocess.check_output(args,cwd=path,text=True)
    def rows(s):
        return [json.loads(line) for line in s.splitlines() if line.strip()]
    for name in ('cycle93','cycle_test','cycle_cost','moments93','bicycle93',
                 'phase4','check98','threshold93','dual98','mirror98'):
        expected=json.loads((path/(name+'.json')).read_text())
        data=json.loads(run(sys.executable,'-B',name+'.py'))
        assert data==expected,name
        print('ok',name,flush=True)
    grid=rows((path/'norm98.jsonl').read_text())
    depth=rows((path/'five_price.jsonl').read_text())
    if not full:
        grid=grid[:3]
        depth=depth[:2]
    with tempfile.TemporaryDirectory() as work:
        exe=str(Path(work)/'norm')
        run(os.environ.get('CXX','c++'),'-std=c++17','-O3','-UNDEBUG','norm98.cpp','-o',exe)
        assert grid==rows(run(exe,*(str(r['n']) for r in grid)))
        assert grid[-1]['sum_e12']<10**12
    print('ok norm98',grid[-1]['sum_e12'],flush=True)
    assert depth==rows(run(sys.executable,'-B','five_price.py',*(str(r['depth']) for r in depth)))
    assert depth[-1]['sum_upper']<10**12
    assert all(a['sum_lower']<=b['sum_upper'] for a in depth for b in depth)
    if full:assert 5*(10**12-depth[-1]['sum_upper'])==98005820190
    print('ok five_price',depth[-1]['sum_upper'],flush=True)

if __name__=='__main__':main('--full' in sys.argv[1:])
