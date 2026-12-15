"""Exact prospective test of the rectangle and the marked two-colour rule.

For each job both a proof from a second enumeration (tilings.solve)
and an output digest are recorded. --case m h j z prints the full proof.
"""
from fractions import Fraction
from itertools import product,combinations
from collections import Counter
from pathlib import Path
from hashlib import sha256
from math import prod,factorial
import json,sys
HERE=Path(__file__).resolve().parent
sys.path.insert(0,str(HERE.parents[1]/'x/kg'))
import tilings as T


def case(m,h,j,z):
    return dict(m=m,reads=[dict(through=h),dict(through=j,z=z)])


def scan(m,z):
    checks=sha256()
    answers=[]
    disagreements=[]
    for h in range(m):
        row=[]
        for j in range(m):
            proof=T.solve(case(m,h,j,z))
            checks.update(json.dumps(proof,sort_keys=True).encode()+b'\n')
            correct=proof['possible']
            row.append('+' if correct else '-')
            if Fraction(z)<0 and T.area(m,h,j,z)['possible']!=correct:
                disagreements.append([h,j,proof])
        answers.append(''.join(row))
    return dict(m=m,z=z,possible=answers,exceptions=disagreements,sha256=checks.hexdigest())


def signed(w):
    return prod(-factorial(a-1) for a in w)*sum(abs(sum(w)-2*sum(v))*c for v,c in T.contained(w))


def marked(m):
    t=m//2
    u,v=m-3,t-2
    data=dict(m=m,reads=[dict(through=u),dict(through=v,above=t)])
    weights={w:signed(w) for w in T.parts(m,m)}
    T.check_rival(m,T.measures(data)[1],weights)
    gap=weights[(m,)]
    assert gap==-2*factorial(m)
    out=[]
    for h,j in [(u,v),(u,v+1),(u+1,v)]:
        trial=dict(m=m,reads=[dict(through=h),dict(through=j,above=t)])
        result=T.solve(trial)
        out.append(dict(h=h,j=j,possible=result['possible'],rank=result['rank'],
                        certificate=sha256(json.dumps(result,sort_keys=True).encode()).hexdigest()))
    return dict(m=m,gap=gap,shapes=len(weights),values=out)


def partitions(xs):
    if not xs:
        yield ()
        return
    i,*tail=xs
    for p in partitions(tail):
        yield ((i,),)+p
        for j,v in enumerate(p):
            yield ((i,)+v,)+p[:j]+p[j+1:]


def lift():
    # Expand all rows of a manageable mixed-sign non-integral example.
    req=case(3,0,0,'-1/2')
    proof=T.solve(req)
    assert not proof['possible']
    M=proof['modulus']
    wc=proof['per_partition']
    seen=set()
    score=0
    equal={}
    _,reads=T.measures(req)
    for pi in partitions(list(range(req['m']))):
        shape=tuple(sorted(map(len,pi),reverse=True))
        w=wc.get(T.key(shape),0)
        for nums in product(*(range(M**len(b)) for b in pi)):
            if sum(nums)%M>=abs(w):
                continue
            row=tuple(sorted(zip(pi,nums)))
            assert row not in seen
            seen.add(row)
            sign=1 if w>0 else -1
            score+=sign*(len(pi)==1)
            for i,f in enumerate(reads):
                for n in range(len(pi)+1):
                    for locks in combinations(row,n):
                        if sum(len(a) for a,b in locks)<=f[0]:
                            name=(i,locks)
                            equal[name]=equal.get(name,0)+sign*T.weight(shape,f)
    assert not any(equal.values()) and score==int(proof['gap'])*M**(req['m']-1)
    return dict(request=req,proof=proof,rows=len(seen),equal=len(equal),gap=score)


def main():
    trials=[]
    for z in ('-1','-2','-1/2','-3/2','-2/3','-4/3','1','2','1/2','3/2'):
        for m in range(2,11):
            trials.append(scan(m,z))
        print('done',z,flush=True)
    block=[marked(m) for m in (5,7,9,11,13,15)]
    return dict(test='tenth-plan.json',trials=trials,marked=block,lift=lift(),
                rectangle=sum(row['m']**2 for row in trials if Fraction(row['z'])<0),
                controls=sum(row['m']**2 for row in trials if Fraction(row['z'])>0),
                missed=sum(len(row['exceptions']) for row in trials))


if __name__=='__main__':
    if '--case' in sys.argv:
        m,h,j,z=sys.argv[2:]
        print(json.dumps(T.solve(case(int(m),int(h),int(j),z)),indent=2))
    else:
        v=main()
        raw=json.dumps(v,sort_keys=True,indent=2)+'\n'
        path=HERE/'tiles.json'
        if '--check' in sys.argv:
            assert path.read_text()==raw
        else:
            path.write_text(raw)
        print({k:w for k,w in v.items() if k!='trials' and k!='marked'})
        print([(x['m'],[s['possible'] for s in x['values']]) for x in v['marked']])
