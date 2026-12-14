"""Push previously isolated rows beyond the small-prime wheel; classify their first return."""
from math import gcd
from collections import Counter
import json
import sys
from windows24 import HERE,SOURCE,sites,R

def crosses(n,u,a,d,t,q,ceiling):
    """First nonzero determinant for this source and prime. Solve for c, including parity."""
    w=d*(u//q)
    B=abs(t)+a*R
    for e in range(max(32,(q+abs(t)+B-1)//B),ceiling+1):
        M=2*a*e
        g=gcd(w,M)
        modulus=M//g
        limit=(e*B-abs(t))//q
        for k in range(-limit,limit+1):
            if not k or (a*e-k)%g:continue
            c0=pow(w//g,-1,modulus)*((a*e-k)//g)%modulus
            for c in range(c0 or modulus,e,modulus):
                if gcd(c,e)!=1 or abs(c*t+k*q)>a*e*R:continue
                v=((c*w+k)//(a*e))*q
                if q<v<n-1:
                    return e,c,str(v),q,k


def first(n,row,F):
    rays=[]
    sources=[]
    for (u,a,d,t),fs in zip(sites(n,row),F):
        if len(fs)==1:continue
        for q in sorted(set(fs)):
            rest=fs.copy()
            rest.remove(q)
            p=min(rest)
            c=3*a//d
            v=3*(u//p)
            assert gcd(c,p)==1 and 0<c<p and 1<q<v<n-1 and v%q==0 and v%2
            assert p*v-c*n==3*t//d and abs(p*v-c*n)<=p*R
            rays.append((p,c,str(v),q,0))
            sources.append((q,u,a,d,t))
    same=min(rays)
    e=same[0]
    best=None
    for q,u,a,d,t in sorted(sources):
        hit=crosses(n,u,a,d,t,q,e)
        if hit:
            best=hit
            e=hit[0]
    assert 31<e<=same[0]
    kind='tie' if best and e==best[0]==same[0] else ('ray' if e==same[0] else 'cross')
    def floor(j):
        return min(1+(j*q+abs(t)-1)//(abs(t)+a*R) for q,u,a,d,t in sources)
    return dict(kind=kind,ray=same,first=e,other=best,thresholds=[floor(1),floor(2)])


def run():
    doc=json.loads((HERE/'windows.json').read_text())
    rows=json.loads(SOURCE.read_text())['residual']
    out=[]
    for move in doc['moves']:
        n=int(move['new'])
        for record in move['isolation']:
            if not record['absent']:continue
            i=record['row']
            out.append(dict(n=str(n),i=i,**first(n,rows[i],move['factors'][i])))
    print(Counter(r['kind'] for r in out))
    print('first min,max,<=127',min(r['first'] for r in out),max(r['first'] for r in out),sum(r['first']<=127 for r in out))
    print('k',Counter(r['other'][4] for r in out if r['other']))
    for k in ('ray','cross','tie'):
        print(k,next((r for r in out if r['kind']==k),None))
    return dict(rows=out)


if __name__=='__main__':
    if not __debug__:raise RuntimeError('need assertions')
    data=json.dumps(run(),separators=(',',':'))+'\n'
    path=HERE/'unlock.json'
    if '--check' in sys.argv:
        assert data==path.read_text()
    else:path.write_text(data)
