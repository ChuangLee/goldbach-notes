"""Reread integer addresses in X48/plan.json. No third-party packages."""
from collections import defaultdict
from fractions import Fraction as Q
import json
import math
from pathlib import Path
import subprocess
import sys

CUTS=('4','22/5','5')
TOL=(Q(1,50),Q(3,80),Q(1,100))


def rows():
    return {'primary':[2**20+30*i+2*(i%7)+6 for i in range(12)],
            'holdout24':[2**24+210*i+2*(i*i%103)+14 for i in range(10)],
            'holdout26':[2**26+210*i+2*(i%5)+62 for i in range(6)],
            'multiple':[2**k//30030*30030 for k in (20,24,26)]}


def root(n,t):
    """floor(n^t) exactly."""
    p,q=t.numerator,t.denominator
    a,b=0,n+1
    np=n**p
    while b-a>1:
        c=(a+b)//2
        if c**q<=np:a=c
        else:b=c
    return a


def read(path,ns):
    t=[Q(1,5),Q(1,4),Q(1,8),Q(99,200),Q(19,40)]
    lines=[' '.join(map(str,[n]+[root(n,v) for v in t])) for n in ns]
    answer=subprocess.run([str(path)],input='\n'.join(lines)+'\n',text=True,
                          stdout=subprocess.PIPE,check=True).stdout
    ret=[json.loads(line) for line in answer.splitlines()]
    assert [r['N'] for r in ret]==ns
    return ret


def iter_counts(row,i):
    c=row['base'][i][:]
    yield 0,c
    for q,*pairs in row['events']:
        c=[a+b for a,b in zip(c,pairs[i])]
        yield q,c


def weights(c,r=Q(1,2)):
    if not sum(c): return None
    return sum(w*(-r)**i for i,w in enumerate(c,1))/sum(c)


def point(row,i):
    events=list(iter_counts(row,i))
    N=row['N']
    k=sum(q**22>N**5 for q,c in events[1:])
    return [events[j][1] for j in (0,k,-1)]


def grouping(raw,N,scheme,i):
    g=defaultdict(lambda:[0,0,0,0])
    for q,(h,c,x,y,j,k) in raw:
        a={'one':0,'three':int(q**4>N)+int(q**3>N),'atomic':q}[scheme]
        xs,ys=(j,k) if i else (x,y)
        v=g[a]
        g[a]=[v[0]+h,v[1]+c,v[2]+xs,v[3]+ys]
    return list(g.values())


def price(g):
    # Integer inputs. The gap can have either sign. Accumulate each term as
    # an exact rational before rounding a display copy once at the end.
    H,C,X,Y=map(sum,zip(*g))
    t=Q(6,5)
    def f(b): return t*b/(1+(t-1)*b)
    def neg(v): return max(0,-v)
    V=H+C
    b0=Q(H,V)
    pooled=X-f(b0)*(X+Y)
    pure=0
    negative=0
    jensen=0
    residual=0
    for h,c,x,y in g:
        b=Q(h,h+c)
        d=x-f(b)*(x+y)
        pure+=max(d,0)
        negative+=neg(d)
        jensen+=t*(t-1)*(h+c)*(b-b0)**2/((1+(t-1)*b)*(1+(t-1)*b0)**2)
        residual+=(f(b0)-f(b))*(x+y-h-c)
    assert pure-max(0,pooled)==negative-neg(pooled)+jensen+residual
    return [pure,max(0,pooled),negative,neg(pooled),jensen,residual]


def singular(n):
    # Only used for finite normalizations in X22, never in sign decisions.
    s=1.320323631693739
    while n%2==0: n//=2
    p=3
    while p*p<=n:
        if n%p==0:
            s*=(p-1)/(p-2)
            while n%p==0:n//=p
        p+=2
    return s*(n-1)/(n-2) if n>1 else s


def dec(x):
    return round(float(x),9) if x is not None else None


def report_row(row,i):
    N=row['N']
    cells=point(row,i)
    wr=weights(row['whole'][i][1:])
    events=list(iter_counts(row,i))
    ps=[weights(c) for c in cells]
    trimmed=[weights([0,*c[1:]]) for c in cells]
    lower,q=min((weights(c),q) for q,c in events)
    upper,r=max((weights(c),q) for q,c in events)
    xs=row['aux']
    f=math.log(N)**2/(singular(N)*(N/2))
    # For the exact price decomposition U is first converted to P units.
    w=math.log(N)/(N/2)
    tables={}
    for s in ('one','three','atomic'):
        gs=grouping(row['shell'],N,s,i)
        raw,pooled,negative,neg0,jensen,rem=price(gs)
        assert sum(g[2] for g in gs)==xs[6+i]
        tables[s]=list(map(dec,[raw*f,pooled*f,negative*f,neg0*f,jensen*w,
                                  (jensen+rem)*f-jensen*w]))
    return dict(counts=cells,half=list(map(dec,ps)),ordinary_sign=[dec(weights(c,Q(1))) for c in cells],
                delete_P=list(map(dec,trimmed)),unrestricted=dec(wr),
                all_cutoffs=[len(events),[q,dec(lower)],[r,dec(upper)]],
                shell=tables,thin=xs[10+i])


def screen(data):
    res=dict(N=len(data))
    for i,key in enumerate(('real','rot210')):
        def stat(vals,ok):
            pairs=[(x,n) for x,n in vals if x is not None]
            first=next(([n,str(x)] for x,n in pairs if not ok(x)),None)
            return dict(seen=len(pairs),success=sum(bool(ok(x)) for x,n in pairs),
                        first_miss=first,min=[dec(min(pairs)[0]),min(pairs)[1]] if pairs else None,
                        max=[dec(max(pairs)[0]),max(pairs)[1]] if pairs else None)
        t=[(row['N'],point(row,i)) for row in data]
        neg=[[weights(c),n] for n,cells in t for c in cells[-1:]]
        result={'old_NEG':stat(neg,lambda x:x<Q(-1,8))}
        for j,u in enumerate(CUTS):
            result[u]={'half':stat([(weights(cs[j]),n) for n,cs in t],lambda x:x<=TOL[j]),
                       'delete_P':stat([(weights([0,*cs[j][1:]]),n) for n,cs in t],lambda x:x<=TOL[j]),
                       'lambda':stat([(weights(cs[j],Q(1)),n) for n,cs in t],lambda x:x<=0)}
        def extrema(row,i,op):
            return op((weights(c) for q,c in iter_counts(row,i) if sum(c)),default=None)
        for op in (min,max):
            result['adaptive_'+op.__name__]=stat([(extrema(row,i,op),row['N']) for row in data],
                                               lambda x:x<=Q(1,100))
        result['unrestricted']=stat([(weights(row['whole'][i][1:]),row['N']) for row in data],
                                    lambda x:x<=Q(1,100))
        res[key]=result
    return res


def main(bin_path,out):
    out=Path(out)
    ns=rows()
    large=read(bin_path,[n for arr in ns.values() for n in arr])
    small=read(bin_path,list(range(64,8193,2)))
    compact=[]
    for row in large:
        compact.append(dict(N=row['N'],real=report_row(row,0),rot210=report_row(row,1),
                        two_factor_C=row['aux'][3:6],miss=row['aux'][:3]))
    counts={'small':screen(small),'batches':{k:screen([x for x in large if x['N'] in v])
                                       for k,v in ns.items()},'large':screen(large)}
    tab={}
    for mode in ['real','rot210']:
        vals=[r[mode]['shell'] for r in compact]
        tab[mode]={}
        for sch in ['one','three','atomic']:
            costs=[x[sch][0] for x in vals]
            diff=[x[sch][0]-x['one'][0] for x in vals]
            tab[mode][sch]=dict(min=min(costs),max=max(costs),
                 delta_to_one=[dec(min(diff)),dec(max(diff))],above_02=sum(x>.02 for x in costs),
                 above_20=sum(x>.20 for x in costs))
    counts['shell']=tab
    counts['finite_C2_C']=sum(x['two_factor_C'][0] for x in compact)
    def dump(f,d,indent=2):
        (out/f).write_text(json.dumps(d,ensure_ascii=False,indent=indent,allow_nan=False)+'\n')
    dump('readings.json',compact,None)
    dump('summary.json',counts)
    # Raw input tables are compact in row form. q-rows are enough to regroup.
    (out/'real.jsonl').write_text(''.join(json.dumps(x,separators=(',',':'))+'\n' for x in large))


if __name__=='__main__':
    main(*sys.argv[1:])
