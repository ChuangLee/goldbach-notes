"""Transfer synthesized effects to unchanged arithmetic addresses.
The selection interface gets only lower labels. All upper information used
by the audit (including ground truth) is charged separately.
"""
import argparse
from functools import lru_cache
from itertools import combinations_with_replacement
import hashlib
import json
from math import isqrt
import numpy as np
from mine import HERE, write, dilate
from reflection import Source

PLAN = json.loads((HERE/'plan.json').read_text())
W = PLAN['tile']


def mask(bits):
    return sum(1<<int(j) for j in bits)


def sites(n, control):
    src = Source(n,PLAN['k'])
    x = src.x
    a,b = src.prime[x],src.prime[n-x]
    fixed = 0
    if control:
        order = np.argsort(x%210,kind='stable')
        key = x[order]%210
        starts = np.r_[0,np.nonzero(key[1:]!=key[:-1])[0]+1]
        take = np.arange(len(x))-1
        take[starts] = np.r_[starts[1:],len(x)]-1
        assert (key[take]==key).all()
        fixed = int((take==np.arange(len(x))).sum())
        b = b.copy()
        b[order] = b[order[take]]
    assert not any(np.any(b & ((n-x)%p==0)) for p in range(2,isqrt(n)+1) if p**PLAN['k']<=n)
    return x,a,b,fixed


def count(t,word,idx,rows,cols):
    return np.bincount(t[idx]*cols+word[idx],minlength=rows*cols).reshape(rows,cols)


def margins(t,word,b,rows,d):
    good = b.nonzero()[0]
    # One total and d independent totals, not the full joint histogram.
    return np.column_stack([np.bincount(t[good],minlength=rows)]+
        [np.bincount(t[good[(word[good]>>j&1)==1]],minlength=rows) for j in range(d)])


def independent(caps, obs):
    """Check *every* tile, including unpurchased ones, by conditional 2x2 tables.
    Scale 2. u=2*count(11*). The last margin ranges over an integer interval.
    Endpoints in u break at integers in the unscaled problem, slopes at most two.
    Return the first legal u for both scales. No support mask is used.
    """
    D,a,b,c = (2*obs.T)
    found = np.full((len(D),2),-1,dtype=np.int64)
    for u in range(min(a.max(),b.max())+1):
        y = np.column_stack((D-a-b+u,a-u,b-u,np.full(len(a),u)))
        local = (y>=0).all(1) & (y<=2*(caps[:,:4]+caps[:,4:])).all(1)
        ok = local & (np.maximum(y-2*caps[:,:4],0).sum(1)<=c) & (c<=np.minimum(y,2*caps[:,4:]).sum(1))
        found[ok & (found[:,1]<0),1]=u
        if u%2==0:
            found[ok & (found[:,0]<0),0]=u
    return found


def half(caps, y):
    """Solve the four active columns by the Gram identity on the generated support."""
    d,*b=map(int,y)
    z = {}
    for i,cap in enumerate(caps):
        if cap:
            # A column has three agreements with itself, one with each other column.
            z[i]=sum(v if i>>j&1 else d-v for j,v in enumerate(b))-d
            if not 0<=z[i]<=2*cap:
                return
    if any(v%2 for v in z.values()):
        return z


def trim(d,caps,report):
    """Integral fillings on each strict subreport, obtained only from available sites."""
    avail=[i for i,c in enumerate(caps) for _ in range(int(c))]
    D,*y=report
    result=[]
    # Bounded DP. Keep one choice at each attainable cumulative reading.
    for drop in range(d):
        js=[j for j in range(d) if j!=drop]
        target=(D,*(y[j] for j in js))
        ways={(0,)*d:[]}
        for x in avail:
            add=(1,*(x>>j&1 for j in js))
            for a,picked in list(ways.items()):
                k=tuple(u+v for u,v in zip(a,add))
                if all(u<=v for u,v in zip(k,target)):
                    ways.setdefault(k,picked+[x])
            if target in ways:
                break
        result.append(ways[target])
    return result


def signed(on,d):
    """Small signed certificate. Demand plus one negative site equals three sites."""
    for a,b,c in combinations_with_replacement(on,3):
        cols=[(a>>i&1)+(b>>i&1)+(c>>i&1)-1 for i in range(d)]
        if all(v in [0,1] for v in cols):
            minus=sum(u<<i for i,u in enumerate(cols))
            if minus in on:
                return [[a,b,c],[minus]]


@lru_cache(maxsize=1)
def four_rules():
    rules = dilate.compile_changes(dilate.binary(4),2,2)['intervals']
    return sorted({tuple(r['on']) for r in rules if r['report']==[1]*4})


@lru_cache(maxsize=65536)
def four(k):
    on=[i for i in range(16) if k>>i&1]
    if any(i^15 in on for i in on):
        return
    if not all(any(i^15^(1<<j) in on for i in on) for j in range(4)):
        return
    x = next((q for q in four_rules() if set(q)<=set(on)),None)
    if x:
        s = signed(on,4)
        if s:
            return x,s


def location(n,i,x,t,a,b,k,d,y):
    row = np.flatnonzero(t==i)
    return dict(n=n,tile=int(i),width=W,low=W*int(i),d=d,
                x=x[row].tolist(),left=a[row].astype(int).tolist(),right=b[row].astype(int).tolist(),
                count=int((a[row]&b[row]).sum()),capacity=k.tolist(),report=y.tolist(),
                drop=trim(d,k,list(map(int,y))))


def run(n,control):
    x,a,b,fixed = sites(n, control)
    t = x//W
    rows = int(t[-1])+1
    size = np.bincount(t)
    live = size>0
    ids = np.arange(rows)
    letters = x>>1&15
    k4 = count(t,letters,~a,rows,16)
    k3 = k4[:,:8]+k4[:,8:]
    motif = json.loads((HERE/'motifs.json').read_text())[2]['intervals']
    support = (k3>0) @ (1<<np.arange(8))
    filters = [mask(row['on']) for row in motif]
    assert all(len(r['on'])==4 and len(r['off'])==4 and
               mask(r['on'])^mask(r['off'])==255 for r in motif)
    selected = np.isin(support,filters)
    order = ids[selected]
    # Query only selected reports, using the physical right addresses there.
    read = selected[t]
    partial = margins(t[read],letters[read],b[read],rows,3)
    matches = {}
    for i in order:
        z = half(k3[i],partial[i])
        if z:
            matches[int(i)]=z
    # Independent full information from here on.
    y = margins(t,letters,b,rows,4)
    check = independent(k3, y[:,:4])
    ok = (check[:,0]<0)&(check[:,1]>=0)
    assert list(matches)==ids[ok].tolist()
    assert np.array_equal(partial[selected],y[selected,:4])
    examples = []
    for i,z in matches.items():
        v = location(n,i,x,t,a,b,k3[i],3,y[i,:4])
        v.update(half=[[j,z[j]] for j in sorted(z)])
        examples.append(v)
    # Transfer to four reports. This additional audit uses all upper labels.
    center = np.all(y==np.array([2,1,1,1,1]),axis=1)
    flag = (k4>0) @ (1<<np.arange(16))
    big = []
    for i in ids[center]:
        r = four(int(flag[i]))
        if r:
            plus,neg=r
            v = location(n,i,x,t,a,b,k4[i],4,y[i])
            v.update(half=[[j,1] for j in plus],signed=neg)
            big.append(v)
    assert all(v['count']>=1 for v in examples+big)
    bits=np.array([int(v).bit_length() for v in size])*4
    key=hashlib.sha256(x.tobytes()+a.tobytes()+b.tobytes()).hexdigest()
    ans=dict(n=n,rows=len(x),fixed=fixed,broken=0,tiles=int(live.sum()),full_bits=int(bits.sum()),
             selected=len(order),selected_bits=int(bits[selected].sum()),queried_rows=int(read.sum()),
             fractional=int(((check[:,1]>=0)&live).sum()),integer=int(((check[:,0]>=0)&live).sum()),
             three=len(examples),central=int(center.sum()),four=len(big),pairs=int((a&b).sum()),
             digest=key,first=examples[:1]+big[:1])
    return ans,examples+big


def batch(split):
    results = {}
    for label,control in [('real',False),('rotation',True)]:
        grid = [(1<<p)+v for p in PLAN[split] for v in PLAN['offsets']]
        rows,details = zip(*(run(n,control) for n in grid))
        total = {k:sum(r[k] for r in rows) for k,v in rows[0].items() if type(v)==int and k!='n'}
        cat = [[x['n'],x['tile'],x['d']] for group in details for x in group]
        results[label]=dict(total=total,runs=rows,hits=cat)
        print(split,label,total)
    return results


if __name__=='__main__':
    p=argparse.ArgumentParser()
    p.add_argument('split',choices=['first','test'])
    split=p.parse_args().split
    write(split,batch(split))
