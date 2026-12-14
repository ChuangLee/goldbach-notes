"""Fixed experiments; all compilations and intermediate streams are local and temporary."""
from concurrent.futures import ThreadPoolExecutor
from pathlib import Path
import tempfile
import json
import os
import subprocess
import sys
import hashlib

from audit_rows import evaluate
from sieve import classify
from period import make
from windows import prove

HERE=Path(__file__).resolve().parent


def native(job,folder,*args):
    exe=folder/job
    subprocess.run([os.environ.get('CXX','c++'),'-O3','-std=c++17',str(HERE/(job+'.cpp')),'-o',str(exe)],check=True)
    r=subprocess.run([exe,*map(str,args)],capture_output=True,check=True)
    stat=json.loads(r.stderr)
    stat['sha256']=hashlib.sha256(r.stdout).hexdigest()
    return stat,list(map(json.loads,r.stdout.splitlines()))


def forward(folder):
    stats,rows=native('scan',folder)
    assert not rows and stats['both']==0
    return stats


def reverse(folder):
    stats,rows=native('inverse',folder,500000000000)
    assert len(rows)==stats['candidates']
    return dict(scan=stats,candidates=rows,**evaluate(rows))


def primitive(folder):
    stats,rows=native('reflect',folder,5000)
    assert not rows
    return dict(fixed_depth=stats,**classify())


def generated():
    with tempfile.TemporaryDirectory() as name,ThreadPoolExecutor(3) as pool:
        a,b,c=pool.map(lambda fn:fn(Path(name)),[forward,reverse,primitive])
    z=next(case for case in c['cases'] if case['seed']['a']==2)
    d=make(z)
    n,x=int(d['N']),int(d['x'])
    tree={}
    for p in (x,x+6,1153,n-1153):
        prove(p,tree)
    d['split']=['1153',str(n-1153)]
    d['certificates']={p:[g,list(map(str,F))] for p,(g,F) in sorted(tree.items())}
    return dict(forward=a,reverse=b,primitive=c,period=d)


if __name__=='__main__':
    if not __debug__:raise RuntimeError('use Python without -O')
    out=generated()
    for name,value in out.items():
        dest=HERE/(name+'.json')
        raw=json.dumps(value,ensure_ascii=False,separators=(',',':'))+'\n'
        if '--write' in sys.argv:dest.write_text(raw)
        else:assert raw==dest.read_text(),name
        print(name,len(raw),hashlib.sha256(raw.encode()).hexdigest()[:16])
