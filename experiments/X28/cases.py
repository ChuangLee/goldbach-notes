"""Build reading tables from outward bounds and two independent prior experiments."""
from fractions import Fraction as Q
import json
from pathlib import Path
import sys

HERE = Path(__file__).resolve().parent
sys.path.insert(0,str(HERE.parents[1]/'x/kg'))
import price
from chain import instance


def read(name):
    return json.loads((HERE/name).read_text(encoding='utf-8'))


def base(data,i,j):
    """P, A=R_i, B=R_j minus R_i, i < j. Six ordered pair cells."""
    a,b,c,d = map(Q,data['rows'][i])
    l,u,r,s = map(Q,data['rows'][j])
    rows = []
    def add(key,mask,lo,hi):
        rows.append(dict(id=key,row=mask,lo=str(lo),hi=str(hi)))
    for key,small,large,low,high in (
        ('P',[1,1,0,0,0,0],[1,1,1,0,0,0],1,1),
        ('A',[0,1,0,1,0,0],[0,1,0,1,1,0],c,d),
        ('B',[0,0,1,0,1,0],[0,0,1,0,1,1],r-d,s-c)):
        add(key+i,small,low*a,high*b)
        add(key+j,large,low*l,high*u)
    return rows,c*r


def cross(data,variant):
    rows,lower=base(data,'8','9')
    count=[0,0,0,1,1,0]
    pp=[1,0,0,0,0,0]
    if variant=='cap':
        rows.append(dict(id='empty',row=pp,hi=0))
    elif variant=='cross':
        rows.append(dict(id='density',row=count,lo=str(lower*Q(19,20))))
    elif variant!='floor':
        raise ValueError(variant)
    return dict(mode='table',labels=['PP','PA','PB','AA','AB','BB'],
                target=pp if variant=='cross' else count,
                bounds=rows,sense='max' if variant=='cap' else 'min')


def coverage(data,i,theta,variant):
    # A=R_i, B=R_8 minus A. V = [A+B,Z_i], T = [A,A+B].
    rows,_=base(data,i,'8')
    pp=[1,0,0,0,0,0]
    count=[0,0,0,1,1,0]
    v=[0,1,1,1,1,0]
    p=dict(mode='table',labels=['PP','PA','PB','AA','AB','BB'],bounds=rows)
    if variant=='bound':
        rows.append(dict(id='coverage',row=[theta.denominator*x-theta.numerator*y
                                             for x,y in zip(count,v)],lo=0))
        return dict(p,target=pp)
    if variant=='empty':
        rows.append(dict(id='empty',row=pp,hi=0))
    elif variant!='minimum':
        raise ValueError(variant)
    p.update(target=count,sense='max' if variant=='empty' else 'min')
    ends=[r for r in rows if r['id'] in ('A'+i,'B'+i)]
    assert len(ends)==2
    low,high=[sum(Q(r[s]) for r in ends) for s in ('lo','hi')]
    return price.normalize(p,v,low,high)


def old_cases():
    # M61: all triple projections. No target information in the masks.
    cube=read('../M61/cube.json')
    labels=[s for s,_,_ in cube['words']]
    target=[int(lags==[2,1,1,2]) for _,lags,_ in cube['words']]
    masks=[]
    for i in range(4):
        proj=[s[:i]+s[i+1:] for s in labels]
        masks.extend([int(x==p) for x in proj] for p in sorted(set(proj)))
    yield 'triple',dict(mode='minorant',labels=labels,target=target,cells=masks)
    # X27: single-divisor/remaining-minimum masks recover AB and AC, not BC.
    cube=read('../X27/cube.json')[0]
    ns=cube['rows']
    obs={}
    for i,n in enumerate(ns):
        fs=[p for p in cube['primes'] if n%p==0]
        for d in [1]+fs:
            key=d,min(p for p in fs if p!=d)
            obs.setdefault(key,[0]*len(ns))[i]=1
    cells=list(obs.values())
    for mode in ('uniform','minorant'):
        yield mode,dict(mode=mode,labels=list(map(str,ns)),target=[1]+[0]*7,cells=cells)
    # The same two masks read at a price. The joint is allowed, but noisy.
    joint=[1]+[0]*7
    yield 'noisy',dict(mode='minorant',labels=list(map(str,ns)),target=joint,
                       cells=cells+[joint],cost=[0]*len(cells)+['1/5'])


def bundles(data):
    m=read('../M62/margins.json')
    prior=dict(mode='margins',**{k:m[k] for k in ('m','row','col')})
    for name,p in [('m62',prior),('chain',instance(3,8,40)),('dense',instance(3,8,40,10**6)),
                   ('edge',instance(3,8,24,8)),('next',instance(3,8,25,8))]:
        yield name,dict(problem=p,solution=price.solve(p))
    for name in ('cross','cap','floor'):
        p=cross(data,name)
        yield name,dict(problem=p,solution=price.solve(p))
    for i,theta,name in [('6',Q(13,20),'cover'),('24/5',Q(3,5),'four')]:
        for variant in ('bound','empty','minimum'):
            p=coverage(data,i,theta,variant)
            yield name+'-'+variant,dict(problem=p,solution=price.solve(p))
    for name,p in old_cases():
        yield name,dict(problem=p,solution=price.solve(p))


if __name__=='__main__':
    build='--build' in sys.argv
    path=HERE/'cases'
    if build:
        path.mkdir(exist_ok=True)
    for name,bundle in bundles(read('limits.json')):
        out=path/(name+'.json')
        text=json.dumps(bundle,ensure_ascii=False,separators=(',',':'))+'\n'
        if build:
            out.write_text(text,encoding='utf-8')
        if out.read_text(encoding='utf-8')!=text:
            raise ValueError(name+' changed')
        result=price.verify(bundle['problem'],bundle['solution'])
        print(name,result['status'],result['value'])
