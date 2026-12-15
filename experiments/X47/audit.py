"""Exact ledgers and whole-table matching controls. Run from the repository root."""
from fractions import Fraction as Q
from itertools import combinations, product
from math import comb, gcd
from pathlib import Path
import importlib.util
import json

ROOT = Path(__file__).resolve().parents[2]


def mass():
    spec = importlib.util.spec_from_file_location('mirror47', ROOT/'x/rev/gen/X22/mirror.py')
    mirror = importlib.util.module_from_spec(spec)
    spec.loader.exec_module(mirror)
    rows=[]
    for k,s,inv in [(24,12,10**6),(24,12,12**12),(32,16,16**16)]:
        old=mirror.bounds(k,s,inv)
        b={key:Q(value,old['scale']) for key,value in old['upper'].items()}
        # v(P)=1+o(1); v(E)=-u_E; half the two-sided sieve envelopes.
        e_c=b['eps_Z']/2+b['eps_K']/2+b['E']
        e_b=b['eps_B']/2
        e_f=e_c+b['tau']*e_b
        rows.append(dict(k=k,s=s,inv=inv,
             err_C=str(e_c),err_F=str(e_f),
             err_C_upper=float(e_c),err_F_upper=float(e_f),
             v_C_lower=float(1-e_c),v_F_lower=float(1-e_f),
             square_C_lower=float((1-e_c)**2),square_F_lower=float((1-e_f)**2),
             t_break_C_upper=float(Q(99,100)/(1-e_c)**2),
             t_break_F_upper=float(Q(99,100)/(1-e_f)**2),
             exceeds_point_99=bool((1-max(e_c,e_f))**2>Q(99,100)),
             inputs=old))
    return {'units':'v(A)=-lim (log N/N) sum lambda(n) A(n); every interval includes o(1)',
            'rules':['abs(v(C)-1)<=eps_Z/2+eps_K/2+u_E',
                     'abs(v(F)-1)<=abs(v(C)-1)+tau*eps_B/2'],
            'rows':rows}


def matching(n,k):
    # Actual integer addresses, synthetic labels. Every site passes 2,3,5.
    sites=[a for a in range(2,n-1) if gcd(a,30)==1]
    assert all(n-a in sites for a in sites) and n//2 not in sites
    edges=[(a,n-a) for a in sites if a<n-a]
    m=len(edges)
    assert 0<k<=m
    singles={a:0 for a in sites}
    pairs={e:0 for e in combinations(sites,2)}
    sums={}
    states=0
    examples=[]
    for selected in combinations(edges,k):
        for orientations in product((0,1),repeat=k):
            word=sorted(edge[bit] for edge,bit in zip(selected,orientations))
            assert len(word)==k and not (set(word)&{n-a for a in word})
            states+=1
            if len(examples)<2:examples.append(word)
            for a in word: singles[a]+=1
            for a,b in combinations(word,2):
                pairs[a,b]+=1
                sums[a+b]=sums.get(a+b,0)+1
    assert states==comb(m,k)*2**k
    marginal=Q(k,2*m)
    off=Q(k*(k-1),4*m*(m-1))
    baseline=Q(k*(k-1),2*m*(2*m-1))
    assert all(Q(c,states)==marginal for c in singles.values())
    assert all(Q(c,states)==(0 if a+b==n else off) for (a,b),c in pairs.items())
    for s in range(4,2*n):
        copies=sum(a+b==s for a,b in pairs)
        assert Q(sums.get(s,0),states)==(0 if s==n else copies*off)
    # Remove the independent-set constraint but keep exactly K labels.
    base_states=base_target=0
    for word in combinations(sites,k):
        base_states+=1
        base_target+=sum(a+b==n for a,b in combinations(word,2))
    assert base_states==comb(2*m,k)
    assert Q(base_target,base_states)==m*baseline>0
    return dict(N=n,K=k,sites=sites,matching=edges,states=states,
                site_marginal=str(marginal),target_pair_marginal='0',
                other_pair_marginal=str(off),uniform_K_baseline=str(baseline),
                relative_other_pair_increase=str(off/baseline-1),
                diagonal_moments='unchanged, equal to site marginal',
                pair_checks=len(pairs),examples=examples,
                remove_no_double_constraint=dict(states=base_states,
                    mean_target_pairs=str(Q(base_target,base_states))),
                target_count_every_state=0)


def transfer():
    out=[]
    for n in [60060,120120,240240]:
        sites=[a for a in range(2,n-1) if gcd(a,30)==1]
        m=len(sites)//2
        # Use only a prescribed density, not primality or the Goldbach count.
        k=m//2
        off=Q(k*(k-1),4*m*(m-1))
        base=Q(k*(k-1),2*m*(2*m-1))
        out.append(dict(N=n,addresses=2*m,K=k,
                        relative_offtarget_change=str(off/base-1),
                        expected_target_pairs_erased=str(m*base),
                        offdiagonal_probability_change=str(off-base)))
    return out


def inventory():
    tree=json.loads((ROOT/'x/rev/summary.json').read_text())
    carriers=json.loads((ROOT/'x/rev/gen/R21/carriers.json').read_text())['carriers']
    snap=json.loads((ROOT/'web/atlas/snapshot.json').read_text())
    return dict(tree_round=tree['round'],tree_nodes=tree['nodes'],
                tree_leaves=tree['leaves'],root_sufficient_sets=tree['cuts'],
                old_atlas={k:snap[k] for k in ('revision','nodes','edges')},
                R21_sets=len(carriers),
                R21_explicit_carriers=sum(v['leaf']!='-' for v in carriers.values()),
                R21_blind=[k for k,v in carriers.items() if v['note']=='blind'])


if __name__=='__main__':
    print(json.dumps(dict(inventory=inventory(),mass=mass(),
          matching=[matching(60,4),matching(90,5)],transfer=transfer()),ensure_ascii=False,indent=2))
