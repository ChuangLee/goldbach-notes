"""Independent checks on limiting masks, late blocks and finite 0/1 capacity."""
from collections import Counter
from fractions import Fraction
from itertools import product
from math import gcd,prod
from pathlib import Path
import json,sys
HERE=Path(__file__).resolve().parent
sys.path.insert(0,str(HERE.parents[1]/'x/kg'))
import tailspace


def menu():
    move={str(i):{str(i+1):1} for i in range(4)}
    move.update(total={'total':1},pow={'pow':'1/2'})
    a={'0':1,'1':1}
    b={'0':1,'4':1}
    out=dict(total={'total':1},goal={'0':1},a=a,b=b,pow={'pow':1},
             pa=dict(a,pow=1),pb=dict(b,pow=1))
    return dict(start={'0':1,'total':1,'pow':1},move=move,outputs=out,
                left=['total','a'],right=['total','b'])


def jobs():
    given=menu()
    def test(letters,cost=None):
        t=dict(given,left=['total']+letters,right=['goal'])
        if cost is not None:
            t['cost']=cost
        return t
    return dict(compare=given,a=test(['a']),b=test(['b']),both=test(['a','b']),
                noisy_a=test(['pa']),resolved_a=test(['pa','pow']),
                noisy_b=test(['pb']),resolved_b=test(['pb','pow']),
                dual=test(['pa','pb']),triple=test(['pow','pa','pb']),
                prices=test([],dict(pa=2,pb=1,pow=1)))


def active(N,j):
    return any(gcd(s,N)==1 and 4*j+6>3*s and 2*j+1<2*s
               for s in range(1,2*j+4,2))


def values(j):
    a=int(j in (0,1))
    b=int(j in (0,4))
    z=Fraction(1,2**j)
    return dict(total=1,goal=int(j==0),a=a,b=b,pow=z,pa=z+a,pb=z+b)


def rank(cols):
    M=[list(map(Fraction,v)) for v in cols]
    n=0
    for i in range(len(M[0]) if M else 0):
        pick=next((j for j in range(n,len(M)) if M[j][i]),None)
        if pick is None:
            continue
        M[n],M[pick]=M[pick],M[n]
        row=M[n]
        for j in range(n+1,len(M)):
            M[j]=[x*row[i]-y*M[j][i] for x,y in zip(M[j],row)]
        n+=1
    return n


def verify(N,report,job):
    P=report['primes']
    cell,=[c for c in report['cells'] if [p for p in P if N%p==0] in c['divides']]
    early=[j for j in range(5) if active(N,j)]
    assert early==cell['early']
    sites=early+[j for j in range(41,49) if active(N,j)]
    assert len(sites)>=len(early)+2
    readings={k:[values(j)[k] for j in sites] for k in job['outputs']}
    def sufficient(a,b):
        return rank([readings[k] for k in a])==rank([readings[k] for k in a+b])
    lhs,rhs=job['left'],job['right']
    for a,b,k in [(lhs,rhs,'left_to_right'),(rhs,lhs,'right_to_left')]:
        assert sufficient(a,b)==cell[k]['possible']
        if cell[k]['possible']:
            for f,formula in cell[k]['formula'].items():
                for j in sites:
                    assert values(j)[f]==sum(Fraction(c)*values(j)[x] for x,c in formula.items())
    if 'cost' in job:
        options=[]
        for bits in product(range(2),repeat=len(job['cost'])):
            names=[k for k,b in zip(job['cost'],bits) if b]
            if sufficient(lhs+names,rhs):
                options.append((len(names),sum(job['cost'][k] for k in names)))
        t=cell['upgrade']
        assert (min(options) if options else None)==(
            (len(t['query']),t['load']) if t['possible'] else None)
    return cell


def finite(report):
    # Direct integer counts, independently of the rank test on the limit.
    result=[]
    for part in json.loads((HERE/'branches.json').read_bytes()):
        stats=Counter()
        first={}
        samples=0
        for N,size,pairs,_ in part['profiles']:
            caps=dict(pairs)
            for j,c in pairs:
                assert not c or active(N,j)
            _,prob1,prob4,other=[caps.get(0,0),caps.get(1,0),caps.get(4,0),
                                sum(c for j,c in pairs if j not in (0,1,4))]
            est={'a':bool(prob1 and caps[0]),'b':bool(prob4 and caps[0]),
                 'both':bool(prob1 and prob4 and caps[0] and other)}
            d={k:{} for k in ('a','b','both','a_to_b','b_to_a')}
            gap=set()
            for z,a,b,r in product(*(range(c+1) for c in [caps[0],prob1,prob4,other])):
                samples+=1
                t=z+a+b+r
                A=z+a
                B=z+b
                for query,key,value in [('a',(t,A),z),('b',(t,B),z),('both',(t,A,B),z),
                          ('a_to_b',(t,A),B),('b_to_a',(t,B),A)]:
                    if d[query].setdefault(key,value)!=value:
                        gap.add(query)
            assert {k:k in gap for k in est}==est
            for k in ('a','b','both','compare'):
                if k=='compare':
                    fail='a_to_b' in gap or 'b_to_a' in gap
                    expected=N%105!=0
                else:
                    fail=k in gap
                    expected={'a':N%3!=0,'b':N%35!=0,'both':N%3!=0 and N%35!=0}[k]
                assert not fail or expected
                stats[k+'_observed']+=fail
                stats[k+'_permitted']+=expected
                if fail:
                    first.setdefault(k,[N,pairs])
        result.append(dict(window=part['window'],stats=stats,first=first,tested=samples))
    return result


def main():
    plans=jobs()
    results={k:tailspace.solve(w) for k,w in plans.items()}
    for key,t in results.items():
        modulus=prod(t['primes'])
        assert modulus==105
        seen=Counter()
        for N in range(2,2*modulus+1,2):
            c=verify(N,t,plans[key])
            seen[c['kind']]+=1
        assert all(Fraction(seen[k],modulus)==Fraction(v) for k,v in t['density'].items())
        print(key,t['density'],t['price'])
    live=finite(results)
    print(live)
    for name,raw in [('gate-input',menu()),('density',dict(plans=plans,reports=results,physical=live))]:
        path=HERE/(name+'.json')
        result=json.dumps(raw,sort_keys=True,indent=2)+'\n'
        if '--check' in sys.argv:
            assert path.read_text()==result
        else:
            path.write_text(result)


if __name__=='__main__':
    main()
