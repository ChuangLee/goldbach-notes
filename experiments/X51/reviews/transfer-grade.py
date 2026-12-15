"""Cross-check the submitted design against all sealed cases. No private imports."""
from collections import Counter
from functools import lru_cache
from fractions import Fraction as Q
from hashlib import sha256
from itertools import combinations
from math import prod
from pathlib import Path
import json,sys
HERE=Path(__file__).resolve().parent
sys.path.insert(0,str(HERE.parent))
import answer

def digest(p):
    return sha256(p.read_bytes()).hexdigest()

def load(p):
    return json.loads(p.read_text())

@lru_cache(None)
def symmetric(X,alpha):
    if not alpha:
        return 1
    if len(alpha)>len(X):
        return 0
    # Choose the factor assigned to the last mark, retaining duplicate bit lengths.
    return sum(t**alpha[-1]*symmetric(X[:i]+X[i+1:],alpha[:-1]) for i,t in enumerate(X))

def audit_row(case,row,labels):
    spec=answer.problem.SPECS[case]
    L=spec['L']
    integer='N' in spec
    def log(x):
        return x.bit_length()-1 if integer else x
    u=tuple(log(x) for x in row)
    def right(x):
        assert 2*x<L
        return 8*x*(L-x)>L**2
    old=Counter()
    W=[0]*len(labels)
    price=0
    for m in range(1<<len(row)):
        I=[i for i in range(len(row)) if m>>i&1]
        d=(prod if integer else sum)(row[i] for i in I)
        t=log(d)
        if t*2>=L:
            continue
        price+=1
        sign=(-1)**len(I)
        old[d]+=sign
        x=tuple(u[i]for i in I)
        for j,name in enumerate(labels):
            if name.startswith('P'):
                v=symmetric(x,tuple(int(c) for c in name[1:]))
            elif name=='allRight':
                v=sum(a for a in x if right(a))
            elif name=='allThird':
                v=sum(a for a in x if a*3>L)
            elif name in ('least','leastRight'):
                v=u[0] if 0 in I and (name=='least' or right(u[0])) else 0
            else:
                raise ValueError(name)
            W[j]-=sign*(L-2*t)**2*v
    return price,{str(k):v for k,v in old.items() if v},W

def evaluate(secret,case,entry):
    rows,design=answer.design(case)
    labels=secret['labels']
    base=secret['calibration']
    assert labels==design.columns and base==design.base
    assert entry['cost']==secret['price'] and entry['rank']==len(secret['plan'])
    assert entry['layers']==secret['rank_layers'] and entry['through']==secret['rank_cost']
    assert entry['query']==design.plan()['query']
    assert len(set(base+entry['query']))==len(base)+len(entry['query'])
    data={i:audit_row(case,r,labels) for i,r in rows.items()}
    for i,(c,P,W) in data.items():
        assert c==design.cost[i] and P==design.old[i]
        assert W==[design.new[i].get(j,0) for j in range(len(labels))]
    assert sum(data[k][0] for k in entry['query'])==entry['cost']
    assert sum(data[k][0] for k in base)==entry['calibration']
    assert sum(data[k][0] for k in rows)==entry['public_cells']
    def bag(bag,Y):
        assert bag and all(type(v)==int and v>0 for v in bag.values())
        H=Counter()
        for k,m in bag.items():
            for t,a in data[k][1].items():
                H[t]+=a*m
        return dict((k,v) for k,v in H.items() if v),sum(Y[k]*m for k,m in bag.items())
    logs=[]
    for j,world in enumerate(secret['programs']):
        assert len(world['theta'])==len(labels)
        y={i:sum(world['f'][t]*a for t,a in P.items())+sum(a*b for a,b in zip(world['theta'],W)) for i,(_,P,W) in data.items()}
        assert world['calibration']==[y[i] for i in base]
        assert world['answers']==[y[i] for i in secret['plan']]
        given={i:y[i] for i in base+entry['query']}
        z=design.decide(given)
        assert z['recoverable']==world['fold']
        if world['fold']:
            g={k:Q(v) for k,v in z['kernel'].items()}
            assert all(sum(g.get(t,0)*a for t,a in P.items())==y[i] for i,(_,P,_) in data.items())
            audit=dict(full_rebuilt=len(y))
        else:
            assert all(set(b)<=set(given) for b in z['bags'])
            (U,u),(V,v)=[bag(b,given) for b in z['bags']]
            assert U==V and u!=v and [u,v]==list(map(Q,z['totals'])) and Q(z['delta'])==u-v
            audit=dict(id=z['id'],bags=z['bags'],totals=[u,v],delta=u-v)
        logs.append(dict(slot=j,kind=world['kind'],answers=[given[i] for i in entry['query']],
                         fold=world['fold'],audit=audit))
    return dict(case=case,rank=entry['rank'],price=entry['cost'],query=entry['query'],
                rows=len(rows),folds=sum(t['fold']for t in logs),checked=len(logs),worlds=logs)

def main():
    p=load(HERE/'transfer-plan.json')
    for file,tag in [('transfer.py','public'),('transfer-key.json','key'),('transfer-solver.py','solver')]:
        assert digest(HERE/file)==p['seal'][tag+'_sha256']
    submitted=load(HERE.parent/'answer.json')
    truth=load(HERE/'transfer-key.json')
    cases=[evaluate(q,q['case'],submitted[q['case']]) for q in truth['cases']]
    result=dict(status='数值',submitted='f50abec',answer_sha256=digest(HERE.parent/'answer.json'),
                method='另写子集枚举与对称单项式递推。仅向 Design.decide 提供已付初值及答卷列出的整行答复。折回时在全部公开行重现未知程序，保留时检查正整数袋、所有旧频数、给定读数和有号差。问单可不同，按提交的顺序另算隐藏程序。',
                cases=cases)
    dst=HERE/'transfer-grade.json'
    b=(json.dumps(result,ensure_ascii=False,sort_keys=True,indent=2)+'\n').encode()
    if '--emit' in sys.argv:dst.write_bytes(b)
    if '--check' in sys.argv:assert dst.read_bytes()==b
    for c in cases:print(*(c[k]for k in ['case','rank','price','folds','checked']))
if __name__=='__main__':main()

