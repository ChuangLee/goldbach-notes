"""Sealed author code. From checkout root run python3 -B .../transfer-solver.py --check."""
import sys,json,hashlib
from pathlib import Path
from collections import Counter
from fractions import Fraction
from math import prod
from random import Random
sys.path.insert(0,str(Path('experiments/X51/reviews').resolve()))
from transfer import SPECS,source,inspect,marks,labels,baseline

def dot(v,w):
    return sum(a*b for a,b in zip(v,w))

def insert(tab,v):
    v=list(map(Fraction,v))
    for i in tab:
        if v[i]:
            a=v[i]
            v=[x-a*y for x,y in zip(v,tab[i])]
    if not any(v):
        return False
    i=next(j for j,x in enumerate(v) if x)
    tab[i]=[x/v[i] for x in v]
    return True

def clean(d):
    return {k:v for k,v in d.items() if v}

def add(a,b,r):
    for k,v in b.items():
        a[k]+=r*v

def run(case,rng):
    rows,B=source(case)
    names=labels(case)
    spec=SPECS[case]
    m,L=spec['m'],spec['L']
    data={k:(*inspect(case,row),marks(case,row)) for k,row in rows.items()}
    units={}
    for k in B:
        _,p,_=data[k]
        un=set(p)-set(units)
        assert len(un)==1
        t,=un
        assert abs(p[t])==1
        rep=Counter({k:p[t]})
        for u,c in p.items():
            if u!=t:
                add(rep,units[u],-p[t]*c)
        units[t]=clean(rep)
    assert set(units)=={t for _,p,_ in data.values() for t in p}
    # For each row solve the unique reference combination using the public calibration.
    dif={}
    trades={}
    for k,(_,p,w) in data.items():
        a=Counter({k:1})
        for t,c in p.items():
            add(a,units[t],-c)
        a=clean(a)
        old=Counter()
        for b,c in a.items():
            add(old,data[b][1],c)
        assert not clean(old)
        dif[k]=[sum(c*data[b][2][j] for b,c in a.items()) for j in range(len(w))]
        trades[k]=a
    sortedkeys=sorted(set(rows)-set(B),key=lambda k:(data[k][0],len(rows[k]),rows[k],k))
    tab={}
    plan=[]
    rank_cost=[]
    for k in sortedkeys:
        c=data[k][0]
        if insert(tab,dif[k]):
            plan.append(k)
        if not rank_cost or rank_cost[-1][0]!=c:
            rank_cost.append([c,len(plan)])
        else:
            rank_cost[-1][1]=len(plan)
    tab2={}
    layers=[]
    for j in sorted(set(map(len,rows.values()))):
        for k in rows:
            if len(rows[k])==j:
                insert(tab2,dif[k])
        layers.append([j,len(tab2)])
    assert len(tab2)==len(plan)
    programs=[]
    for kind in ['ordinary','polarized','high','least-left','all-right','mixed','least','single']:
        coeff={name:0 for name in names}
        if kind=='polarized':
            # Complete fourth-power expansion on the formal lengths.
            coeff.update(P4=1,P13=4,P22=3,P112=6,P1111=1)
        if kind=='high':coeff['P'+'1'*m]=1
        if kind=='least-left':coeff.update(least=1,leastRight=-1)
        if kind=='all-right':coeff['allRight']=1
        if kind=='mixed':coeff={k:rng.randint(-6,6) for k in names}
        if kind=='least':coeff['least']=1
        if kind=='single':coeff['P2']=1
        # Add a collapsed all-prime term to avoid degenerate zero programs.
        coeff['P1']+=rng.choice([-5,-4,-3,3,4,5])
        theta=[coeff[k] for k in names]
        # Unannounced nuisance takes the same public values on every calibration row.
        def g(t):
            u=t.bit_length()-1 if 'N' in spec else t
            return (L-2*u)**2
        f={t:g(t)-sum(c*dot(data[b][2],theta) for b,c in a.items()) for t,a in units.items()}
        y={k:sum(f[t]*c for t,c in p.items())+dot(w,theta) for k,(_,p,w) in data.items()}
        witness=next((k for k in plan if dot(dif[k],theta)),None)
        assert bool(witness)==any(dot(v,theta) for v in dif.values())
        for k,(_,p,w) in data.items():
            assert y[k]-sum(g(t)*c for t,c in p.items())==dot(dif[k],theta)
        cert=None
        if witness:
            a=trades[witness]
            delta=sum(c*y[b] for b,c in a.items())
            assert delta
            cert=dict(row=witness,plus={b:c for b,c in a.items() if c>0},minus={b:-c for b,c in a.items() if c<0},gap=delta)
        programs.append(dict(kind=kind,theta=theta,f=f,calibration=[y[b] for b in B],answers=[y[b] for b in plan],fold=witness is None,proof=cert))
    rng.shuffle(programs)
    return dict(case=case,source=baseline(case),labels=names,plan=plan,price=sum(data[b][0] for b in plan),
                rank_cost=rank_cost,rank_layers=layers,calibration=B,programs=programs,
                witnesses=[dict(id=k,row=rows[k],cost=data[k][0],trade=trades[k],response=dif[k]) for k in plan])

def main():
    rng=Random(4288713297)
    output=dict(proof=[
        'Let Z be the signed ordinary histogram and W the vector of menu values. The calibration Z_B is triangular in the published order with unit diagonal up to sign. Its inverse is integral.',
        'A row has an ordinary-predicted value Z_i Z_B^(-1) y_B. Its defect is A_i theta where A=W-Z Z_B^(-1) W_B. For any theta and calibration there is exactly one nuisance kernel that gives those calibrated values.',
        'If tested rows span the defect space, equal answers force equal fold decisions. An unspanned row gives two worlds sharing all queried answers, via a rational null vector. This works along the all-folding path of any adaptive plan.',
        'After any price cutoff, no independent plan can include more rows of price up to the cutoff than that rank. The increasing-cost basis attains every cutoff bound simultaneously. All prices are positive.',
        'Splitting the integer relation e_i-Z_i Z_B^(-1) e_B by sign gives two positive bags with equal ordinary responses. Each blind retained program has an explicit example.',
        'At integer addresses every mark depending only on the divisor is already absorbed by an unrestricted arithmetic kernel. Its factor list follows by unique factorization. The unselected factors can matter for global least marks.'
    ],cases=[run(s,rng) for s in SPECS])
    blob=(json.dumps(output,sort_keys=True,ensure_ascii=False,separators=(',',':'))+'\n').encode()
    path=Path(__file__).with_name('transfer-key.json')
    if '--emit' in sys.argv:path.write_bytes(blob)
    if '--check' in sys.argv:assert path.read_bytes()==blob
    print(hashlib.sha256(blob).hexdigest())
    for x in output['cases']:
        print(x['case'],len(x['plan']),x['price'],x['rank_layers'],[(v['kind'],v['fold']) for v in x['programs']])
if __name__=='__main__':main()

