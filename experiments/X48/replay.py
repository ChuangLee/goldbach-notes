"""From the repo root, python3 -B experiments/X48/replay.py [--search]."""
from pathlib import Path
from subprocess import run
from tempfile import TemporaryDirectory
from time import monotonic
import json
import sys
import os

root=Path(__file__).resolve().parent
os.chdir(root)


def replay(t):
    start=monotonic()
    issues=[]
    checked=[]
    def check(name):
        ref=root/name
        new=t/name
        if ref.read_bytes()!=new.read_bytes():
            def load(p):
                if p.suffix=='.jsonl':
                    return [json.loads(r) for r in p.read_text().splitlines()]
                return json.loads(p.read_text())
            if load(ref)!=load(new):
                issues.append(name)
                print('DIFF',name,flush=True)
                return
        checked.append(name)
        print(round(monotonic()-start,1),name,'OK',flush=True)
    def output(stem,*args,save=None):
        name=save or stem+'.json'
        with (t/name).open('w') as dest:
            run([sys.executable,'-B',stem+'.py',*args],stdout=dest,check=True)
        check(name)
    for src in sorted(root.glob('*.cpp')):
        run([os.getenv('CXX','c++'),'-std=c++17','-O3','-Wall','-Wextra',src,'-o',t/src.stem],check=True)
    for stem in ('bounds','nested','periods','cover','boost','third','exception','tri','slices','recover','extensions','local'):
        output(stem)
    for binary,mesh in [('fourth',[512,1024,2048,4096]),('fifth',[512,1024,1536,2048])]:
        with (t/(binary+'.jsonl')).open('w') as dst:
            run([t/binary,*map(str,mesh)],stdout=dst,check=True)
        check(binary+'.jsonl')
    output('deep',t)
    output('short',t/'short')
    output('calibration',t/'short.json',t/'short')
    for stem,bins,files in [
        ('real',['read'],['readings.json','real.jsonl','summary.json']),
        ('swap',['read','swap'],['swaps.json','swap-stats.json']),
        ('color',['color'],['colors.jsonl','color.json']),
        ('relative',['relative','large'],['relative.json','relative.jsonl']),
        ('cover-read',['cover-read'],['cover-real.json']),
        ('race',['race'],['race.json']),
        ('majority',['majority'],['majority.json'])]:
        run([sys.executable,'-B',stem+'.py',*[t/b for b in bins],t],check=True)
        for f in files:check(f)
    output('audit',t/'read',t/'cover-read',t)
    output('check',t/'majority',t/'race',t)
    if '--search' in sys.argv:output('tri','--search',save='scan.json')
    assert not issues,issues
    print('verified',len(checked),'files')


if __name__=='__main__':
    with TemporaryDirectory(prefix='gb-X48-') as tmp:
        replay(Path(tmp))
