"""Collate solver stdout into local products and optional append-only R4 ledgers."""
import sys
import json
from pathlib import Path

from engine import HERE,ROOT
from bv import budgets,CUTS
from learn import HOLD,TRAIN


def lines(path):
    return [json.loads(line) for line in path.read_text().splitlines()]


def emit(file,rows):
    (HERE/file).write_text(''.join(json.dumps(r,allow_nan=False)+'\n' for r in rows))


def collect(directory,append):
    def read(prefix):
        return [r for f in sorted(directory.glob(prefix+'*.jsonl')) for r in lines(f)]
    bv=read('bv')
    grh=read('grh')
    relax=read('relax')
    diag,=[r for r in relax if r['mode']=='diagonal']
    relax=[r for r in relax if r['mode']=='relax']
    assert len(relax)==11 and all(r['N']==262144 for r in relax)
    relax.sort(key=lambda r:('info' not in r,'del2' in r,r.get('eps',r.get('del2',0))))
    ns=(262144,1048576)
    assert len(bv)==230 and len(grh)==106
    for n in ns:
        g=[r for r in grh if r['N']==n]
        assert len({(r.get('fam'),r.get('kappa'),r.get('cut'),r.get('hard')) for r in g})==53
        assert sum(r['N']==n and 'info' in r for r in bv)==1
        for eps in budgets(n):
            block=[r for r in bv if r['N']==n and r.get('eps')==eps]
            assert len(block)==19 and {r.get('cut') for r in block}==set(CUTS)|{None}
    bv.sort(key=lambda r:(r['N'],r.get('eps',0),r.get('cut','')))
    grh.sort(key=lambda r:(r['N'],'info' not in r,'hard' in r,'cut' in r,r.get('fam')!='base'))
    front=sorted(read('front'),key=lambda r:(r['N'],r['eps']))
    assert len(front)==4
    (HERE/'front.json').write_text(json.dumps(dict(diagonal=diag,twist=front),indent=2)+'\n')
    for prefix,expected in [('hold',[TRAIN[1],*HOLD]),('red',[*TRAIN,*HOLD]),
                            ('stream',[*TRAIN,*HOLD,*[2**e for e in range(25,31)]]),
                            ('grow',[*TRAIN,*HOLD,*[2**e for e in range(25,31)]])]:
        rows=sorted(read(prefix),key=lambda r:r['N'])
        assert [r['N'] for r in rows]==sorted(expected)
        for row in rows:
            if prefix in ('stream','grow'):
                assert sum(h for d,h,k in row['cover'])==row['positive']
                row.setdefault('duplicate',0)
        emit(prefix+'.jsonl',rows)
    for mode,rows in [('bv',bv),('grh',grh),('relax',relax)]:
        dst=ROOT/'x/rev/gen/R4'/(mode+'.jsonl')
        old=lines(dst)
        same=[r for r in old if r['N'] in ns]
        print(mode,len(rows),'existing',len(same))
        if append:
            assert not same,mode
            with dst.open('a') as fp:
                for r in rows:
                    print(json.dumps(r,allow_nan=False),file=fp)


if __name__=='__main__':
    collect(Path(sys.argv[1]),sys.argv[2:]==['--append'])
