"""Verify the branch instrument at its original snapshot, or against live inputs."""
from itertools import combinations
from contextlib import closing
from random import Random
import json,sys
from pathlib import Path
from collections import Counter

HERE=Path(__file__).resolve().parent
sys.path.insert(0,str(HERE.parents[1]/'x/kg'))
import atlas,terms,intervene,withdraw


def actual():
    with closing(atlas.connect()) as db:
        return terms.evaluate(db,'term:branches')['value']


def responses(r,live):
    before=sorted(set().union(*(r['branches'][i] for i in live)))
    stream=[before]
    for t in r['plan']:
        a=[]
        for c,disable in t['asks']:
            ids=live if c is None else live.intersection(r['filters'][c])
            a.append(any(set(r['supports'][i]).isdisjoint(disable) for i in ids))
        stream.append(a)
    return stream


def transverse(family,protect=frozenset()):
    # Independent enumeration within each component, including the empty family.
    atoms=sorted(set().union(*family)-protect)
    for count in range(len(atoms)+1):
        for sub in combinations(atoms,count):
            if all(not s.isdisjoint(sub) for s in family):
                return count
    raise AssertionError('not an antichain')


def minimum_data(S,r,worlds):
    A,B=map(set,worlds)
    assert set().union(*(set(r['branches'][i]) for i in A))==set().union(
            *(set(r['branches'][i]) for i in B))
    out=[]
    for k in [None,*r['summary']['open']]:
        F=set(range(len(S))) if k is None else set(r['filters'][k])
        scores=[]
        for U,V in [(A,B),(B,A)]:
            for e in F&(U-V):
                scores.append(sum(transverse([S[i] for i in V&F&set(p['members'])],S[e])
                                  for p in r['plan']))
        if scores:
            out.append(min(scores))
    return min(out)


def stress(r):
    S=list(map(frozenset,r['supports']))
    options=[]
    for comp in r['plan']:
        rows=comp['members']
        variables=sorted(set().union(*(S[i] for i in rows)))
        # Directly enumerate each possible setting of every local premise.
        condition={i:sum(1<<variables.index(t) for t in S[i]) for i in rows}
        allbits={tuple(i for i,v in condition.items() if p&v==v)
                 for p in range(1<<len(variables))}
        assert allbits=={tuple(row) for row,_,_ in comp['table']}
        for c,D in comp['asks']:
            assert len(D)<=r['summary']['width']
            F=range(len(S)) if c is None else r['filters'][c]
            assert all(not S[i].isdisjoint(D) for i in F if i not in rows)
        for active,before,word in comp['table']:
            valid=set(active)|set(range(len(S)))-set(rows)
            # The other components are maximally masked here.
            assert sorted(set().union(*(r['branches'][i] for i in valid)))==before
            local=[]
            for c,D in comp['asks']:
                F=valid if c is None else valid&set(r['filters'][c])
                local.append('1' if any(S[i].isdisjoint(D) for i in F) else '0')
            assert ''.join(local)==word
        options.append(sorted(allbits))
    rng=Random(33547)
    for j in range(100):
        live=set().union(*(rng.choice(part) for part in options))
        assert intervene.decode(r,responses(r,live))==sorted(live)
    details=[]
    for rival in [r['root_rival'],r['rival']]:
        if rival is None:
            continue
        streams=[]
        for family in rival['active']:
            world=set().union(*(S[i] for i in family))
            assert [i for i,s in enumerate(S) if s<=world]==family
            seen=responses(r,set(family))
            assert intervene.decode(r,seen)==family
            streams.append(seen)
        a,b=streams
        changes=[[j,k] for j in range(1,len(a)) for k in range(len(a[j])) if a[j][k]!=b[j][k]]
        assert changes
        details.append(dict(active=rival['active'],signals=streams,diff=changes))
    assert minimum_data(S,r,r['rival']['active'])==r['summary']['width']
    return dict(masked=[len(t) for t in options],random_combinations=100,audited=details)


def run(groups):
    result={}
    for k,options in [('single',{}),('positive',dict(filters='positive')),
                      ('signed',dict(filters='signed')),('cells',dict(filters='cells'))]:
        r=intervene.plan(groups,options)
        hit=stress(r)
        head={x:r[x] for x in ['summary','prices','root_rival','rival']}
        print(k,r['summary'])
        result[k]=dict(head,check=hit)
        if k=='single':
            raw=dict(r,summary=dict(r['summary'],open=[]))
            assert minimum_data(list(map(frozenset,r['supports'])),raw,r['root_rival']['active'])==r['summary']['root']
    return result


if __name__=='__main__':
    load=HERE/'proof-input.json'
    baseline=json.loads(load.read_bytes())
    if '--live' in sys.argv:
        current=actual()
        print('same supports',current==baseline)
        run(current)
    else:
        data=run(baseline)
        raw=json.dumps(data,sort_keys=True,separators=(',',':'))+'\n'
        path=HERE/'proof.json'
        if '--check' in sys.argv:
            assert path.read_text()==raw
        else:
            path.write_text(raw)
