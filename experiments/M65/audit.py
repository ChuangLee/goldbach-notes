from itertools import chain
from pathlib import Path
from subprocess import run
from tempfile import TemporaryDirectory
import json

HERE=Path(__file__).resolve().parent


def audit():
    rows=(json.loads((HERE/'panels.json').read_text())['cases']+
          json.loads((HERE/'octave.json').read_text()))
    with TemporaryDirectory() as tmp:
        exe=Path(tmp)/'verify'
        run(['c++','-std=c++17','-O2',str(HERE/'check.cpp'),'-o',str(exe)],check=True)
        lines=run([str(exe)],check=True,text=True,capture_output=True).stdout.splitlines()
    if len(lines)!=len(rows) or len(lines)!=65:
        raise ValueError('missing rows')
    for line,row in zip(lines,rows):
        if list(map(int,line.split()))!=[row['N'],*chain.from_iterable(row['actual']+row['shift210'])]:
            raise ValueError('independent audit failed at '+str(row['N']))
    print('65 middles, 65 rotations, 8320 matching cell counts')


if __name__=='__main__':
    audit()
