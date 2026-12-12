"""Read redirected outputs. The default only rebuilds local inputs for the next round."""
import sys
import json
from pathlib import Path

HERE=Path(__file__).resolve().parent
GEN=HERE.parents[1]/'x/rev/gen'


def read(p):
    return list(map(json.loads,p.read_text().splitlines()))


def collect(w,append):
    def gather(prefix):
        return [r for p in sorted(w.glob(prefix+'*.jsonl')) for r in read(p)]
    front=gather('fr')
    spectra=gather('out')
    pressure=gather('mut')
    assert len(front)==24 and len(pressure)==6
    assert len(spectra)==45 and all(r.get('status','ok') in ('ok','dead') for r in spectra)
    stats=[]
    near=[]
    for e in (18,20):
        n=2**e
        for mode in ('t5','c3','rough','ledger'):
            raw=gather(str(e)+mode)
            ledger=[r for r in raw if 'ledger' in r]
            assert ledger and all(r==ledger[0] for r in ledger)
            block=[r for r in raw if 'ledger' not in r]
            assert all(r['N']==n and r['mode']==mode for r in raw)
            if mode=='ledger':
                assert len(block)==136
                assert len({(r['eps'],r['cut'],r.get('kap'),r.get('e')) for r in block})==136
            if mode=='rough':
                assert len(block)==26
                for r in block:
                    if 'rho' in r and (r['u'],r['win']) in ((4,'all'),(5,'central+I3')):
                        need=.9985585*r['real']['P']/r['real']['M'] if r['u']==4 else 0.
                        stats.append(dict(N=n,u=r['u'],win=r['win'],threshold=round(need,7),rho=r['rho']))
            if mode in ('t5','c3'):
                scans=[r for r in block if 'scan' in r]
                assert len(scans)==(4 if mode=='t5' else 16)
                for row in scans:
                    tag={'T':'free','CNT3@sqrt+T':'sqrt','CNT3@10%+T':'10%'}.get(row['scan'])
                    if tag is None:
                        continue
                    d,=[f['d'] for f in front if f['N']==n and f['eps']==row['eps'] and f['tag']==tag]
                    for t,v in row['Bstar'].items():
                        assert (v is None)==(float(t)>0 and int(n**float(t))>=d),(n,t,v,d)
            near.extend([ledger[0],*block])
    for name,rows in [('near',near),('spec',spectra)]:
        target=GEN/('R5' if name=='near' else 'R4')/(name+'.jsonl')
        print(name,len(rows))
        if append:
            previous=read(target)
            assert not any(r.get('method')=='spectral_bundle_DR' or r['N']>=262144 for r in previous)
            with target.open('a') as fp:
                for r in rows:
                    print(json.dumps(r,allow_nan=False),file=fp)
    for name,rows in [('front',front),('rough',stats),('pressure',pressure)]:
        (HERE/(name+'.json')).write_text(json.dumps(rows,indent=2,allow_nan=False)+'\n')


if __name__=='__main__':
    collect(Path(sys.argv[1]),sys.argv[2:]==['--append'])
