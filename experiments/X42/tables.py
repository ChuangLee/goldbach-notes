"""Compare capacities and attained sets. All targets act on the same tape."""
from hashlib import sha256
from itertools import combinations
from pathlib import Path
import json,sys
import numpy as np

HERE=Path(__file__).resolve().parent
sys.path[:0]=[str(HERE.parents[1]/'x/kg'),str(HERE.parent/'X38')]
import higher
from verify_boxes import sieve
from verify_panels import bits,addresses


def sources():
    rows=json.loads((HERE.parent/'X38/transfer.json').read_text())['records']
    for row in rows:
        if row['spec']['part']=='prime':
            yield row


def data(row):
    x=row['spec']['x']
    assert row['spec']['k']==5 and row['spec']['shift']==row['spec']['lower']==0
    m=x//2
    v=5*x//4
    P=sieve(v)
    A=np.ones(v+1,dtype=bool)
    A[:m]=False
    A[-2:]=False
    p=2
    while p**5<=x:
        if P[p]:
            A[::p]=False
        p+=1
    Y=np.flatnonzero(A)
    P1=np.flatnonzero(P[m:v-1])+m
    assert addresses(Y)==row['support'] and addresses(P1)==row['hidden']
    J=np.zeros(v+1,dtype=bool)
    J[(49*x+63)//64:63*x//64+1]=True
    b,j=len(P1),int(P[J].sum())
    nums=row['answers']['student']['probes'][:8]
    return x,P,A,J,b,j,nums


def attain(x,P,A,J,b,j,nums,holes):
    # Select only positions strictly above half the largest forbidden sum.
    # If this fails the relaxed capacity may still be attainable.
    keep=A.copy()
    keep[:max(holes,default=0)//2+1]=False
    L=np.flatnonzero(P[:x//2])
    for s in holes:
        keep[s-L]=False
    if j is None:
        selected=np.flatnonzero(keep)[:b]
    else:
        selected=np.sort(np.r_[np.flatnonzero(keep&J)[:j],np.flatnonzero(keep&~J)[:b-j]])
    if len(selected)!=b:
        return None
    assert A[selected].all() and (j is None or J[selected].sum()==j)
    table=P.copy()
    table[x//2:]=False
    table[selected]=True
    # Direct verification, including upper-upper pairs and fixed points.
    actual=[s for s in nums if np.any(table[:s//2+1]&table[s:s-s//2-1:-1])]
    assert not set(holes)&set(actual)
    return dict(miss=holes,hit=actual,hash=addresses(selected))


def empty(f):
    """Shortest explicit list with empty joint continuation."""
    q={frozenset(f['ports']):[]}
    if higher.report(f)['rho'] is None:
        return []
    while q:
        nxt={}
        for s,seen in q.items():
            for i,r in enumerate(f['minimal']):
                t=s.intersection(r)
                if not t:
                    return seen+[i]
                nxt.setdefault(t,seen+[i])
        q=nxt
    raise ValueError('unreachable')


def one(row):
    x,P,A,J,b,j,nums=data(row)
    ports=list(map(str,nums))
    low=bits(P[:x//2][::-1])
    # For a given allowed set of hits, how many upper sites touch no other
    # lower prime? Position y is excluded by a forbidden s when y=s-p.
    banned=[low<<(s-x//2+1) for s in nums]
    inside=bits(A&J)
    outside=bits(A&~J)
    sizes=[]
    for mask in range(1<<len(nums)):
        avail=-1
        for i,occupied in enumerate(banned):
            if not (mask>>i)&1:
                avail&=~occupied
        sizes.append([(inside&avail).bit_count(),(outside&avail).bit_count()])
    out=dict(x=x,ports=ports,b=b,j=j,available=int(J[A].sum()),
             single_min=min(u for mask,(u,v) in enumerate(sizes) if mask.bit_count()==7),
             pair_max=max(u for mask,(u,v) in enumerate(sizes) if mask.bit_count()==6))
    for name,quota in [('two',j),('one',None)]:
        values=[int(u>=quota and v>=b-quota if quota is not None else u+v>=b)
                for u,v in sizes]
        relaxed=higher.infer(dict(ports=ports,values=values))
        low_info=higher.report(relaxed)
        need=empty(relaxed)
        first=list(dict.fromkeys(need+list(range(len(relaxed['minimal'])))))
        attained=[]
        for i in first:
            obs=relaxed['minimal'][i]
            holes=[n for n in nums if str(n) not in obs]
            result=attain(x,P,A,J,b,quota,nums,holes)
            if result:
                assert sorted(map(str,result['hit']))==obs
                attained.append(result)
            # For control, only seek a refutation of a longer common prefix.
            if name=='one' and ((len(attained)==len(need) and
                  higher.report(higher.law([list(map(str,r['hit'])) for r in attained],ports))['rho']==low_info['rho'])
                  or len(attained)>=12):
                break
        # Every singleton hole is a useful upper bound if joint attempts fail.
        if higher.report(higher.law([list(map(str,r['hit'])) for r in attained],ports))['rho'] is None:
            for n in nums:
                if not any(n not in r['hit'] for r in attained):
                    result=attain(x,P,A,J,b,quota,nums,[n])
                    if result:
                        attained.append(result)
        high=higher.law([list(map(str,r['hit'])) for r in attained],ports)
        high_info=higher.report(high)
        # The example indexes the antichain of attained hits, not the relaxed
        # law. Reconstruct it from witnesses, even when only a subset is known.
        example=empty(high)
        if example:
            assert len(example)==high_info['rho']
            assert not set(ports).intersection(*(high['minimal'][i] for i in example))
        out[name]=dict(lower=low_info,upper=high_info,all_minimal=relaxed==high,
                       witness=attained,law=relaxed,example=example)
    return out


def run(check):
    rows=[]
    for row in sources():
        r=one(row)
        print(r['x'],r['j'],r['pair_max'],*[(
              r[k]['lower']['rho'],r[k]['upper']['rho'],r[k]['all_minimal']) for k in ('one','two')],flush=True)
        rows.append(r)
    raw=json.dumps(rows,sort_keys=True,separators=(',',':'))+'\n'
    name=HERE/'tables.json'
    if check:
        assert raw==name.read_text()
    else:
        name.write_text(raw)


if __name__=='__main__':
    run('--check' in sys.argv)
