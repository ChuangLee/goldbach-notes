"""Exact triple screen on the strict middle third."""
from fractions import Fraction as Q
import subprocess
from real import rows,root,dec
import json
from pathlib import Path
import sys


def run(path,ns):
    t=[' '.join(map(str,[n]+[root(n,Q(1,v)) for v in [5,6,7,8]])) for n in ns]
    s=subprocess.run([path],input='\n'.join(t)+'\n',text=True,capture_output=True,check=True)
    lines=[]
    for line in s.stdout.splitlines():
        n,p,*raw=map(int,line.split())
        assert len(raw)==27
        data={}
        for j,tag,threshold in [(0,'5/7',Q(4,7)),(1,'6/8',Q(13,20)),(2,'5/8',Q(1,2))]:
            v=raw[j*9:j*9+9]
            r,u,b,c,d,e,h,k,l=v
            assert p==h+c-b==k+c-l and c<=b<=r and c<=u<=r and e<=d<=r
            def test(m,t):
                if not m or not u:return {}
                return dict(share=dec(Q(t,m)),pass_fixed=t>=threshold*m,
                            relative=dec(Q(r*t,u*m)),pass_relative=bool(9*r*t>=8*u*m))
            data[tag]=dict(raw=v,real=test(b,c),rot210=test(d,e))
        lines.append(dict(N=n,G=p,observations=data))
    assert [r['N'] for r in lines]==list(ns)
    return lines


def report(batch):
    records={}
    for k in batch[0]['observations']:
        for mode in ['real','rot210']:
            data=[(r['N'],r['observations'][k][mode]) for r in batch if r['observations'][k][mode]]
            res={'n':len(data)}
            for key,col in [('pass_fixed','share'),('pass_relative','relative')]:
                fails=[n for n,v in data if not v[key]]
                res[col]=dict(success=len(data)-len(fails),first=fails[:3],
                              min=min((v[col],n) for n,v in data),max=max((v[col],n) for n,v in data))
            records[k+'-'+mode]=res
    return records


def main(path,out):
    sets={'small':list(range(64,8193,2)),'unseen':[2**22+2*(247*i+29) for i in range(10)],
          'original':[v[0] for v in rows().values()]+rows()['multiple'][1:],
          'large':[2**k+2*(k+3) for k in range(27,33)]}
    cases=run(path,[n for v in sets.values() for n in v])
    data={};raw=[]
    for name,seq in sets.items():
        z=cases[:len(seq)]
        cases=cases[len(seq):]
        data[name]=report(z)
        if name!='small':raw+=z
        else:
            first=set(n for v in data[name].values() for k in ('share','relative') for n in v[k]['first'])
            raw+=[u for u in z if u['N'] in first]
    (out/'cover-real.json').write_text(json.dumps(dict(stats=data,readings=raw),indent=2)+'\n')


if __name__=='__main__':
    main(sys.argv[1],Path(sys.argv[2]))
