"""Independent transportation feasibility on the exact physical supports."""
from collections import Counter, defaultdict, deque
import json
import audit


def constrained(tab,fixed,upper=2):
    ans={}
    for b,bucket in enumerate(tab):
        cells=defaultdict(list)
        l,r=Counter(),Counter()
        for x,i,j in bucket:
            cells[i,j].append(x)
            l[i]+=1
            r[j]+=1
        s,t='s','t'
        cap=defaultdict(Counter)
        for (i,j),raw in cells.items():
            if (b,i,j) in fixed:
                c=fixed[b,i,j]
                if not 0<=c<=upper*len(raw):
                    return None
                l[i]-=c
                r[j]-=c
            else:
                cap[('l',i)]['r',j]=upper*len(raw)
        for (k,i,j),c in fixed.items():
            if k==b and c and not cells[i,j]:
                return None
        if min(l.values())<0 or min(r.values())<0:
            return None
        for i,c in l.items():
            cap[s]['l',i]=c
        for j,c in r.items():
            cap[('r',j)][t]=c
        need=sum(l.values())
        while need:
            prev={s:None}
            q=deque([s])
            while q and t not in prev:
                u=q.popleft()
                for v,c in cap[u].items():
                    if v not in prev and c:
                        prev[v]=u
                        q.append(v)
            if t not in prev:
                return None
            v=t
            z=need
            while v!=s:
                u=prev[v]
                z=min(z,cap[u][v])
                v=u
            v=t
            while v!=s:
                u=prev[v]
                cap[u][v]-=z
                cap[v][u]+=z
                v=u
            need-=z
        for (i,j),raw in cells.items():
            c=fixed.get((b,i,j),cap[('r',j)]['l',i])
            for x in raw:
                w=min(c,upper)
                ans[x]=w
                c-=w
            assert c==0
    assert audit.marginal_view(tab,ans)==audit.marginal_view(tab)
    for (b,i,j),c in fixed.items():
        assert sum(ans[x] for x,u,v in tab[b] if (u,v)==(i,j))==c
    return ans


def check_case(row,f,good='slack',upper=2):
    n=row['N']
    tab=audit.table(n,f,True)
    a=row['actions']
    bad=tuple(a['mass'][:3])
    selected=tuple(a[good][:3])
    fixed={(k,0,0):0 for k in range(4)}
    fixed[bad]=a['mass'][4]
    fixed[selected]=a[good][3]
    w=constrained(tab,fixed,upper)
    if not w:
        return None
    k,i,j=selected
    cycle=[]
    for u,v,inc in [(0,0,1),(i,0,-1),(0,j,-1),(i,j,1)]:
        x=next((x for x,t,r in tab[k] if (t,r)==(u,v) and 0<=w[x]+inc<=upper),None)
        if x is None:
            return None
        cycle.append([x,inc])
    w1=w.copy()
    for x,inc in cycle:
        w1[x]+=inc
    assert audit.marginal_view(tab,w1)==audit.marginal_view(tab,w)
    assert sum(w1[x] for bucket in tab for x,u,v in bucket if not u and not v)==1
    assert sum(w1[x] for x,u,v in tab[k] if (u,v)==(i,j))==a[good][3]+1
    return {'n':n,'upper':upper,'bad':a['mass'],'good':a[good],
            'zero_except_1':[[x,v] for x,v in sorted(w.items()) if v!=1],
            'one_cycle':cycle}


def run(write):
    # The discovery data and the held-out, forward-only data are already frozen.
    # Recompute all discovery decisions without a joined table, then check.
    import sealed
    first=json.loads((audit.ROOT/'results.json').read_text())['grouped']
    nxt=json.loads((audit.ROOT/'sealed.json').read_text())
    small=sealed.primes(audit.isqrt(max(sealed.NEXT)))
    for row in first['rows']:
        direct=sealed.select(row['N'],small)
        assert direct['excess']==row['excess']
        for method,act in row['actions'].items():
            assert direct['actions'][method]==act
    f=audit.sieve(max(sealed.NEXT))
    lost=[]
    for row in nxt['rows']:
        n=row['N']
        tab=audit.table(n,f,True)
        view=audit.marginal_view(tab)
        assert json.loads(json.dumps(view))==row['view']
        ct=audit.audit_table(tab)
        for key,record in row['actions'].items():
            k,i,j=record[:3]
            assert ct[k][i,j]==record[4]
        acts=row['actions']
        if acts and acts['gap'][5] and not acts['diagonal'][5]:
            lost.append([n,acts['gap'],acts['diagonal']])
    n=131358
    tab,view,row=audit.sample(n,f,True)
    actions=row['actions']
    bad=tuple(actions['mass'][:3])
    selected=tuple(actions['gap'][:3])
    threshold=actions['gap'][3]
    assert actions['mass'][7]==actions['gap'][7]==161
    assert actions['mass'][4]==15
    assert actions['gap'][4]==16 and threshold==15
    ct=audit.audit_table(tab)
    all_actions={str((k,i,j)):(k,i,j) for k,(d,l,r) in enumerate(view) for i in l for j in r}
    records=list(audit.records(all_actions,view,ct).values())
    winners=[a for a in records if a[5]]
    assert len(records)==64 and winners==[actions['gap']]
    triples=[]
    for k,(_,l,r) in enumerate(view):
        x,y=sorted(l.values()),sorted(r.values())
        triples.extend([sum(x[:2])+y[0],x[0]+sum(y[:2])])
    assert min(triples)==190
    first_pp=next((k,x) for k,(x,i,j) in enumerate((p for b in tab for p in b),1) if not i and not j)
    assert first_pp==(2,43801)
    # First witness is the nominal all-unit table versus an actual-address zero-PP table.
    old=first['example']
    assert old['N']==n and old['PP']==466
    zero={x:1 for b in tab for x,i,j in b}
    zero.update(old['weights_except_1'])
    assert all(v in (0,1,2) for v in zero.values())
    assert audit.marginal_view(tab,zero)==view
    assert not any(zero[x] for b in tab for x,i,j in b if not i and not j)
    assert all(zero[x]==1 for k,b in enumerate(tab) for x,i,j in b if (k,i,j)==bad)
    # The second witness flips one PP by an alternating four-cycle.
    cycle=check_case(row,f,good='gap',upper=3)
    w0={x:1 for b in tab for x,i,j in b}
    w0.update(cycle['zero_except_1'])
    w1=w0.copy()
    for x,inc in cycle['one_cycle']:
        w1[x]+=inc
    assert all(0<=v<=3 for v in w1.values())
    assert audit.marginal_view(tab,w0)==audit.marginal_view(tab,w1)==view
    diffs=[]
    for rec in records:
        k,i,j=key=tuple(rec[:3])
        c0,c1=[sum(w[x] for x,u,v in tab[k] if (u,v)==(i,j)) for w in (w0,w1)]
        if c0!=c1:
            diffs.append([*key,c0,c1])
        if key==bad:
            assert c0==c1==15
    assert diffs==[[*selected,15,16]]
    levels={}
    for upper in (2,3):
        fixed={(k,0,0):0 for k in range(4)}
        fixed[bad]=15
        levels[str(upper)]=[]
        for number in range(threshold+1):
            fixed[selected]=number
            if constrained(tab,fixed,upper) is not None:
                levels[str(upper)].append(number)
    assert levels['2']==list(range(14)) and levels['3']==list(range(16))
    positions=[(x,n-x,i,j,inc) for x,inc in cycle['one_cycle']
               for y,i,j in tab[selected[0]] if x==y]
    doc={'N':n,'total_D':sum(map(len,tab)),'view':view,'PP':row['PP'],'excess':row['excess'],
         'first_PP':first_pp,'old':actions['mass'],'new':actions['gap'],
         'unique_winner':winners[0],'min_three_lists':min(triples),
         'single_cell_records':sorted(records),'changes_63_fixed':diffs,
         'cycle':cycle,'cycle_positions':positions,'feasible_CC_given_zero_PP':levels,
         'cap2_zero_source':'results.json grouped.example.weights_except_1',
         'cohort1':first['summary'],'cohort2':nxt['summary'],'gap_held_diagonal_lost':lost}
    data=json.dumps(doc,separators=(',',':'))
    path=audit.ROOT/'proof.json'
    if write:
        path.write_text(data+'\n')
    assert json.loads(path.read_text())==json.loads(data)
    print('Two independent table builders agree. Unique winning cell',winners[0])
    print('The two weighted inputs differ on one of 64 CC counts',diffs)
    print('Four altered rows',positions)
    print('Misses after diagonal exclusion',lost)


if __name__=='__main__':
    import sys
    run('--write' in sys.argv)
