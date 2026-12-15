"""X51 no calibration. Score all sealed programs, audit both decisions and reconstruction."""
from pathlib import Path
from hashlib import sha256
from collections import Counter
from fractions import Fraction as Q
from itertools import combinations
from math import prod
import sys,json,runpy
import transfer
HERE=Path(__file__).resolve().parent
sys.path.insert(0,str(HERE.parent))
import zero
blind=runpy.run_path(str(HERE/'zero-check-blind.py'))
SEED='b2b1fc3e5e16a15a004084684b2437f68c4bc14e8ad27c1b7617b3dadd7dd911'

def subsets(s):
    return [t for j in range(len(s)+1) for t in combinations(s,j)]

def independent(tab,v):
    # Sparse integer echelon in the old coordinates, followed by the two global marks.
    v={k:Q(a) for k,a in v.items() if a}
    while v:
        i=min(v)
        if i not in tab:
            tab[i]={k:a/v[i] for k,a in v.items()}
            return True
        coef=v[i]
        for k,t in tab[i].items():
            v[k]=v.get(k,0)-t*coef
            if not v[k]:del v[k]
    return False

def geometry(case):
    rows,_=transfer.source(case)
    L=transfer.SPECS[case]['L']
    R=2**(L//2)
    X={}
    data={}
    for i,r in rows.items():
        t=tuple(p for p in r if p<R)
        X.setdefault(t,i)
        c,a=transfer.inspect(case,r)
        w=transfer.marks(case,r)
        data[i]=c,a,w
        assert data[i]==data[X[t]]
        assert c==len(a)==sum(prod(A)<R for A in subsets(t))
    H={T for t in X for T in subsets(t) if prod(T)<R}
    assert H.issubset(X)
    P=sorted({p for t in X for p in t})
    left=[p for p in P if 2*(L-2*(p.bit_length()-1))**2>=L**2]
    assert len(left)>=2 and prod(left)<R
    # The coefficient of each moment is a sum of like-signed terms over short suffixes.
    terms={}
    maximum=set(S for t in X for S in subsets(t))
    unshort_higher=[]
    for U in sorted(maximum,key=lambda v:(len(v),v)):
        pieces=[(q.bit_length()-1)*(L-2*(prod(U[i:]).bit_length()-1))**2
                for i,q in enumerate(U) if q in left and U[i:] in H]
        if not pieces:continue
        terms[U]=(-1)**(len(U)-1)*sum(pieces)
        if U in H:continue
        assert all(T in H or T in terms for T in subsets(U) if T!=U)
        assert len(U)>=3
        if len(U)==3:
            assert all(T in H for T in subsets(U) if T!=U)
        else:
            unshort_higher.append(U)
    for t,i in X.items():
        LHS=data[i][2][-2]-data[i][2][-1]
        assert LHS==sum(terms.get(U,0)for U in subsets(t))
    triple=[t for t in sorted(terms) if len(t)==3 and t not in H and t in X]
    pairs=[t for t in sorted(X) if len(t)==2 and t not in H]
    candidates=[]
    for t in triple:
        for pair in pairs:
            if len(set(t)&set(pair))==1:
                candidates.append((t,pair))
    assert candidates
    t,pair=candidates[0]
    family=list(dict.fromkeys(subsets(t)+subsets(pair)))
    proofs=[]
    for V in [t,pair]:
        D=Counter()
        signs={}
        gap=[0]*len(data[X[V]][2])
        for S in subsets(V):
            i=X[S]
            s=(-1)**(len(V)-len(S))
            signs[i]=s
            for k,v in data[i][1].items():D[k]+=s*v
            gap=[a+s*b for a,b in zip(gap,data[i][2])]
        assert not any(D.values()) and not any(gap[:-2])
        proofs.append(dict(support=V,sign=signs,marks=gap[-2:]))
    (x,y),(u,v)=[q['marks'] for q in proofs]
    assert x*v-y*u and x-y==terms[t] and u==v
    small_price=sum(data[X[S]][0]for S in family)
    assert small_price==31 and len(family)==10
    old=sum(2**len(T)for T in H)
    basis=[]
    tab={}
    for key in sorted(X,key=lambda t:(data[X[t]][0],t)):
        i=X[key]
        c,z,w=data[i]
        if independent(tab,dict(z)|{R+1:w[-2],R+2:w[-1]}):
            basis.append(i)
    full_price=sum(data[i][0]for i in basis)
    assert len(basis)==len(H)+2 and full_price==old+7+3
    answer=dict(R=R,low=left,distinct_rows=len(X),short_faces=len(H),short_price=old,
                all_left_terms=len(terms),outside_old=len(set(terms)-H),longer=len(unshort_higher),available_triangles=len(triple),available_pairs=len(pairs),
                optimal_layouts=len(candidates),witnesses=proofs,decision=[len(family),small_price],
                reconstruction=[len(basis),full_price],reconstruction_rows=basis)
    return data,answer

def grade(case,worlds):
    data,geom=geometry(case)
    ids=zero.questions(case)
    assert [len(ids),sum(data[i][0] for i in ids)]==geom['decision']
    record=[]
    for slot,program in enumerate(worlds):
        def val(i):
            c,a,w=data[i]
            return sum(program['f'][str(d)]*v for d,v in a.items())+sum(x*y for x,y in zip(w,program['theta']))
        given={k:str(val(k))for k in ids}
        # No baseline values or slot identifiers are passed to the black box.
        result=zero.decide(case,given)
        assert result['complete'] and result['recoverable']==program['fold']
        assert result['rank']==result['visible']==2 and result['cost']==31 and result['query']==ids
        marks=[]
        for bags in result['tests']:
            assert len(bags)==2
            A=Counter()
            W=[0]*len(program['theta'])
            for s,bag in zip([1,-1],bags):
                assert bag and set(bag)<=set(given)
                for p,m in bag.items():
                    assert type(m)==int and m>0
                    for k,v in data[p][1].items():A[k]+=s*m*v
                    W=[a+s*m*b for a,b in zip(W,data[p][2])]
            assert not any(A.values()) and not any(W[:-2])
            marks.append(W[-2:])
        (a,b),(u,v)=marks
        assert a*v!=b*u
        item=dict(slot=slot,source_slot=program['source_slot'],kind=program['kind'],
                  asked=[given[k]for k in ids],fold=program['fold'])
        if program['fold']:
            # Ground-truth check only. A complete kernel is not supplied to the solver.
            assert not any(program['theta'][-2:])
            assert all(sum(program['f'][str(d)]*v for d,v in a.items())+
                    sum(x*y for x,y in zip(w,program['theta']))==val(k)
                    for k,(c,a,w) in data.items())
            kernel={}
            for i,(c,a,w) in sorted(data.items(),key=lambda row:row[1][0]):
                factors=[d for d in a if d not in kernel]
                if len(factors)==1:
                    d=factors[0]
                    kernel[d]=(val(i)-sum(kernel[e]*v for e,v in a.items() if e!=d))*a[d]
            assert all(sum(kernel[e]*v for e,v in a.items())==val(k)for k,(_,a,_)in data.items())
            item.update(ground_truth_rebuilt=len(data))
        else:
            assert result['bags'] in result['tests']
            totals=[sum(int(given[i])*m for i,m in bag.items())for bag in result['bags']]
            assert totals[0]!=totals[1] and totals==list(map(int,result['totals']))
            item.update(bags=result['bags'],difference=totals[0]-totals[1])
        record.append(item)
    return dict(case=case,geometry=geom,submitted=ids,tests=result['tests'],scores=record)

def main():
    pub=json.loads((HERE/'zero-check-blind.json').read_bytes())
    assert blind['public'](SEED)==pub
    programs=blind['records'](SEED)
    result=dict(status='数值',commit='c2c0e11',seed=SEED,seal=pub['key_sha256'],
            scope='无免费读数，考核折回判定和反例。完整恢复普通核另计，原始盲测卡中的重建要求在本次单列。',
            cases=[grade(c,w) for c,w in programs.items()])
    dst=HERE/'zero-check.json'
    raw=(json.dumps(result,sort_keys=True,ensure_ascii=False,indent=2)+'\n').encode()
    if '--emit' in sys.argv:dst.write_bytes(raw)
    if '--check' in sys.argv:assert dst.read_bytes()==raw
    for c in result['cases']:
        g=c['geometry']
        print(c['case'],len(c['scores']),'fold',sum(t['fold']for t in c['scores']),
            g['decision'],g['reconstruction'],g['optimal_layouts'],g['witnesses'])

if __name__=='__main__':main()

