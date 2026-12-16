"""Replay X102 on private copies. The analytic arguments are not part of this test."""
import argparse
import json
import math
import shutil
import subprocess
import sys
import tempfile
from pathlib import Path

E = Path(__file__).resolve().parent
WRITES = "color_check dilation kernel_check lifts local_check oneorder_check resonance_check span102 window_check".split()
STDOUT = "cap_eta cap_eta_audit cap_matrix checks clique_check count_check endpoint_check mirror_check mirror_leng_check scale_check".split()
SELF = "circle half mirror mirror_match nonempty order_check renewal slope_test sparse_order twoscale".split()


def same(u,v):
    if isinstance(u,dict):
        return isinstance(v,dict) and u.keys()==v.keys() and all(same(u[k],v[k]) for k in u)
    if isinstance(u,list):
        return isinstance(v,list) and len(u)==len(v) and all(same(a,b) for a,b in zip(u,v))
    if isinstance(u,float) and isinstance(v,(float,int)):
        return math.isclose(u,v,rel_tol=2e-12,abs_tol=2e-12)
    return u==v


def main():
    ap=argparse.ArgumentParser()
    ap.add_argument('--full',action='store_true',help='include the independent SciPy flow check and all side routes')
    args=ap.parse_args()
    names=(WRITES+STDOUT+SELF if args.full else
           'dilation lifts span102 count_check order_check mirror_check kernel_check oneorder_check'.split())
    with tempfile.TemporaryDirectory() as work:
        d=Path(work)/'X102'
        d.mkdir()
        for p in E.glob('*.py'):
            shutil.copyfile(p,d/p.name)
        for name in SELF+['clique_primes','clique_check']:
            shutil.copyfile(E/(name+'.json'),d/(name+'.json'))
        shutil.copyfile(E.parent/'X98/cycle93.py',d/'cycle93.py')
        errors=[]
        for name in names:
            try:
                cmd=[sys.executable,'-B',name+'.py']
                if name in SELF:cmd.append('--verify')
                out=subprocess.check_output(cmd,cwd=d,text=True)
                if name not in SELF:
                    actual=json.loads((d/(name+'.json')).read_text() if name in WRITES else out)
                    expected=json.loads((E/(name+'.json')).read_text())
                    if not same(actual,expected):
                        raise ValueError('different output')
                print('ok',name,flush=True)
            except Exception as ex:
                errors.append((name,str(ex)))
                print('fail',name,ex,flush=True)
        if errors:raise SystemExit(str(errors))
        print('replayed',len(names))


if __name__=='__main__':
    main()
