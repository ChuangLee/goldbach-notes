"""Offline comparison on real reflected rows. Kept separate from blind policies."""
from collections import Counter, defaultdict, deque
from math import gcd, isqrt
from pathlib import Path
import json
import sys
import blind

ROOT = Path(__file__).resolve().parent
HELD = range(131072,133120,2)


def sieve(n):
    f = [0]*(n+1)
    for p in range(2,isqrt(n)+1):
        if not f[p]:
            for j in range(p*p,n+1,p):
                if not f[j]:
                    f[j] = p
    return f


def table(n,f,grouped):
    buckets = [[] for _ in range(4)]
    z = isqrt(isqrt(81*n//256))
    for x in range(n//3+1,n//2):
        if x%2==0 or gcd(x,n)>1:
            continue
        i,j = f[x], f[n-x]
        if (0<i<=z) or (0<j<=z):
            continue
        k = (24*x-8*n)//n
        if grouped:
            i,j = i%8,j%8
        buckets[k].append((x,i,j))
    return buckets


def marginal_view(tab, weights=None):
    out = []
    for bucket in tab:
        l,r = Counter(),Counter()
        d=0
        for x,i,j in bucket:
            w = 1 if weights is None else weights[x]
            d += w
            if i:
                l[i] += w
            if j:
                r[j] += w
        out.append((d,l,r))
    return out


def audit_table(tab):
    return [Counter((i,j) for x,i,j in bucket) for bucket in tab]


def excesses(view):
    return [sum(l.values())+sum(r.values())-d for d,l,r in view]


def records(actions,view,ct):
    t = excesses(view)
    out = {}
    for name,(k,i,j) in actions.items():
        d,l,r = view[k]
        c = ct[k][i,j]
        out[name] = [k,i,j,t[k],c,max(0,c-t[k]),min(l[i],r[j]),l[i]+r[j]]
    return out


def physical_zero(tab, action=None, upper=2):
    # Edmonds-Karp, decrease each PP row from 1 to 0, restore marginal counts.
    weights={}
    for k,bucket in enumerate(tab):
        c = Counter((i,j) for x,i,j in bucket)
        cap=defaultdict(Counter)
        s,t = 's','t'
        for (i,j),num in c.items():
            if (i or j) and (k,i,j)!=action:
                u,v = (i or s),(-j or t)
                cap[u][v] += (upper-1)*num
                cap[v][u] += num
        need = c[0,0]
        while need:
            prev={s:None}
            q=deque([s])
            while q and t not in prev:
                u=q.popleft()
                for v,w in cap[u].items():
                    if w and v not in prev:
                        prev[v]=u
                        q.append(v)
            if t not in prev:
                return None
            v=t
            r=need
            while v!=s:
                r=min(r,cap[prev[v]][v])
                v=prev[v]
            v=t
            while v!=s:
                u=prev[v]
                cap[u][v]-=r
                cap[v][u]+=r
                v=u
            need-=r
        change=Counter()
        for (i,j),num in c.items():
            if (i or j) and (k,i,j)!=action:
                change[i,j]=(upper-1)*num-cap[i or s][-j or t]
        change[0,0]=-c[0,0]
        for x,i,j in bucket:
            delta=min(upper-1,max(-1,change[i,j]))
            change[i,j]-=delta
            weights[x]=1+delta
            assert 0<=weights[x]<=upper
            if not (i or j):
                assert weights[x]==0
            if (k,i,j)==action:
                assert weights[x]==1
        assert not any(change.values())
    assert marginal_view(tab)==marginal_view(tab,weights)
    return weights


def sample(n,f,grouped):
    tab=table(n,f,grouped)
    view=marginal_view(tab)
    if grouped:
        acts,calls=blind.regular(view),0
    else:
        acts,calls=blind.fine(view,n)
    # Only the auditor constructs the full 2D table, after the decisions.
    ct=audit_table(tab)
    t=excesses(view)
    ans=records(acts,view,ct)
    hindsight=max([(num-t[k],k,i,j,num) for k,c in enumerate(ct)
                   for (i,j),num in c.items() if i and j],default=(0,0,0,0,0))
    g=sum(c[0,0] for c in ct)
    return tab,view,{'N':n,'excess':t,'PP':g,'oracle':hindsight,'actions':ans,'crt_calls':calls}


def report(grouped,f):
    data=[]
    strict=[]
    example=None
    for n in HELD:
        tab,view,row=sample(n,f,grouped)
        data.append(row)
        if min(row['excess'])<0:
            continue
        strict.append(row)
        a=row['actions']
        good='tail' if grouped else 'crt_prior'
        if example is None and a[good][5] and not a['mass'][5] and a[good][6]<=a['mass'][6] and a[good][7]<=a['mass'][7]:
            bad=tuple(a['mass'][:3])
            w=physical_zero(tab,bad)
            if w is not None:
                k,i,j=a[good][:3]
                alt=sum(w[x] for x,l,r in tab[k] if (l,r)==(i,j))
                assert alt<=row['excess'][k]
                example={'N':n,'view':view,'records':a,'weights_except_1':[[x,v] for x,v in sorted(w.items()) if v!=1],
                         'paid_atom_in_zero_table':alt,'PP':row['PP'],'good':good}
    sums={'total':len(data),'hard':len(strict),'oracle':sum(row['oracle'][0]>0 for row in strict)}
    for key in strict[0]['actions']:
        success=[r for r in strict if r['actions'][key][5]]
        miss=[r for r in strict if not r['actions'][key][5] and r['oracle'][0]>0]
        surprise=[r for r in success if not r['actions']['mass'][5]]
        cheap=[r for r in surprise if r['actions'][key][6]<=r['actions']['mass'][6] and r['actions'][key][7]<=r['actions']['mass'][7]]
        sums[key]={'wins':len(success),'miss':len(miss),'first_miss':[r['N'] for r in miss[:4]],
                   'win_mass_miss':len(surprise),'cheaper_wins':len(cheap),
                   'sum_smaller_list':sum(r['actions'][key][6] for r in strict),
                   'sum_both_lists':sum(r['actions'][key][7] for r in strict)}
    sums['witness']=example['N'] if example else None
    print(grouped,sums)
    if example:
        print({k:v for k,v in example.items() if k not in ['weights_except_1','view']})
    return {'summary':sums,'example':example,'rows':data}


def main(write):
    f=sieve(max(HELD))
    data={'action_fields':['bin','i','j','threshold','count','bound','min_postings','sum_postings'],
          'oracle_fields':['excess_over_threshold','bin','i','j','count'],
          'grouped':report(True,f),'fine':report(False,f)}
    path=ROOT/'results.json'
    # JSON normalization for integer map keys.
    serial=json.dumps(data,separators=(',',':'))
    if write:
        path.write_text(serial+'\n')
    assert json.loads(serial)==json.loads(path.read_text())


if __name__=='__main__':
    main('--write' in sys.argv)
