"""Replay the exact checks. --full also rebuilds both arithmetic applications.
The optional floating point sanity check is separate, in hypercheck.py.
"""
import argparse
from pathlib import Path
import json
from subprocess import check_output
import sys

ROOT = Path(__file__).resolve().parent


def load(name):
    return json.loads((ROOT/name).read_text())


def run(cmd, *args):
    path = ROOT/cmd
    return check_output([sys.executable, '-B', path.name, *args], cwd=path.parent)


def verify(full=False):
    if not __debug__:
        raise RuntimeError("checks require enabled assertions")
    if full:
        for cmd in ['app/app.py','app/probe.py','app/compare.py','blindapp/audit.py',
                    'blindapp/sealed.py','blindapp/witness.py']:
            run(cmd)
    for check,args in [('verify_grid',['grid.py']),('verify_moment',[]),
                       ('counter/counter',[]),('phase/check',[])]:
        assert json.loads(run(check+'.py',*args))==load(check+'.json'), check
    results = {}
    for name in ['support','transfer','grid','moments','price','same_rows','app/curve']:
        results[name.split('/')[-1]]=json.loads(run(name+'.py'))
    proof = load('blindapp/proof.json')
    assert proof['changes_63_fixed']==[[1,7,3,15,16]]
    assert proof['cohort2']==load('blindapp/sealed.json')['summary']
    assert proof['cohort1']==load('blindapp/results.json')['grouped']['summary']
    results['choice'] = {k:proof[k] for k in ['N','view','excess','PP','first_PP','new','old',
        'changes_63_fixed','feasible_CC_given_zero_PP','cohort1','cohort2','gap_held_diagonal_lost']}
    results['flow'] = dict(transfer=load('app/results.json')['transfer']['summary'],
                           compare=load('app/compare.json')['summary'])
    results['walsh'] = load('counter/counter.json')['walsh']
    results['phase'] = load('phase/check.json')['phase']
    results['pure'] = load('verify_moment.json')
    results['grid_audit'] = load('verify_grid.json')
    run('dualapp/check.py')
    results['other'] = load('dualapp/check.json')
    return results


if __name__=='__main__':
    parser = argparse.ArgumentParser(description=__doc__)
    parser.add_argument('--full',action='store_true')
    print(json.dumps(verify(parser.parse_args().full),sort_keys=True,ensure_ascii=False,indent=1))
