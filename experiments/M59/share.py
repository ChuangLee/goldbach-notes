"""Share auxiliary primes across the two ends of the reflected pairs. The prime menu is fixed."""
from collections import defaultdict, Counter
from itertools import combinations
from math import isqrt,prod
from hashlib import sha256
from pathlib import Path
import sys
import json
from paired import prefix,ratio,centers,inspect,verify,put,primes


def residue(c,t,p):
    return (-11*c-t)*pow(3*c,-1,p)%p


def optimal(menu,n,controls,rows,free):
    """Count first. A covering gives a disjoint assignment by assigning every row to one class."""
    from functools import lru_cache
    triples=[]
    options=[[] for _ in range(n)]
    for p,rules in menu.items():
        for a,b in rules.items():
            size=b.bit_count()
            assert 1<=size<=3
            if size==3:triples.append((p,a,b))
            if size>=2:
                for i,j in combinations([u for u in range(n) if b>>u&1],2):
                    options[i].append((p,a,j))
                    options[j].append((p,a,i))
    # No protected endpoint prime pays a residual row in any variant.
    for p in controls:
        for e,c,t in rows:
            assert residue(c,t,p) not in [0,1,p-6]
            assert e==1 or residue(e-c,-t,p) not in [0,1,p-6]
    conflict=[sum(1<<j for j,(q,_,y) in enumerate(triples) if p==q or b&y)
              for p,_,b in triples]

    @lru_cache(None)
    def maxpack(bits):
        if not bits:return ()
        i=max((j for j in range(len(conflict)) if bits>>j&1),
              key=lambda j:(bits&conflict[j]).bit_count())
        yes=(i,)+maxpack(bits&~conflict[i])
        if (bits&conflict[i])==1<<i:return yes
        no=maxpack(bits^(1<<i))
        return yes if len(yes)>=len(no) else no

    pack=maxpack((1<<len(triples))-1)
    # A short independent upper certificate. A triple uses three row ids and one prime.
    # All triples meet this fixed set, disjoint triples consume distinct members.
    cover=[97,168,35,4591,113,131,39,33,5801,93,50,117,25,10,67,128,90,75,26,154,118]
    assert len(set(cover))==len(pack)==len(cover)
    assert all(p in cover or any(b>>i&1 for i in cover if i<n) for p,a,b in triples)
    isolates=sum(1<<i for i,adj in enumerate(options) if not adj)
    assert not free&~isolates
    isolates&=~free
    active=n-free.bit_count()
    lower=(active+isolates.bit_count()-len(pack)+1)//2
    used=set()
    todo=((1<<n)-1)&~free
    picks=[]
    for j in pack:
        p,a,b=triples[j]
        assert p not in used and b&todo==b
        picks.append([p,a,[i for i in range(n) if b>>i&1]])
        used.add(p)
        todo^=b

    def fill(todo,single):
        if not todo:return True
        choices={}
        for i in range(n):
            if todo>>i&1:
                choices[i]=[(p,a,j) for p,a,j in options[i] if p not in used and todo>>j&1]
        l=min(choices,key=lambda i:len(choices[i]))
        for p,a,j in sorted(choices[l],key=lambda t:(len(choices[t[2]]),t[0])):
            picks.append([p,a,[l,j]])
            used.add(p)
            if fill(todo^(1<<l)^(1<<j),single):return True
            used.remove(p)
            picks.pop()
        if single:
            for p,rules in menu.items():
                if p in used:continue
                a=min(a for a,b in rules.items() if b>>l&1)
                picks.append([p,a,[l]])
                used.add(p)
                if fill(todo^(1<<l),single-1):return True
                used.remove(p)
                picks.pop()
        return False

    # Postpone forced singles so they never take a prime needed for the matching.
    assert fill(todo&~isolates,2*lower+len(pack)-active-isolates.bit_count())
    assert fill(isolates,isolates.bit_count())
    assert len(picks)==lower
    assert sorted(i for _,_,paid in picks for i in paid)==[i for i in range(n) if not free>>i&1]
    return picks,dict(triple_classes=len(triples),packing=len(pack),cover=cover,
                      isolated_rows=[i for i in range(n) if isolates>>i&1],min_count=lower)


def solve(exact=False,proper=False):
    baseline=json.loads(Path(__file__).with_name('paired.json').read_text())['sample']
    D,T=baseline['D'],baseline['T']
    z,x,M,R=prefix(D,T)
    N=3*x+11
    rows=[]
    units=defaultdict(list)
    for e,c in centers(D):
        for t in inspect(N,e,c,T,R)[2]:
            if e>1:units[ratio(14*e,14*c+t)].append(len(rows))
            rows.append((e,c,t))
    assert len(rows)==185 and len(units)==166
    # Rebuild the residual list independently from actual integers and proper prefix factors.
    from math import gcd
    direct=[]
    for e in range(1,D+1):
        for c in range(1,e+1):
            if gcd(c,e)>1:continue
            mid=c*N//e
            for v in range(mid-T,mid+T+1):
                if v%2==0 or not N//2<v<=N-3 or abs(e*v-c*N)>e*T:continue
                if all(not 1<gcd(a,M)<a for a in (v,N-v)):direct.append((e,c,e*v-c*N))
    assert direct==rows
    free=0
    if proper:
        # A small complementary integer may itself be composite even when it divides M.
        for i,(e,c,t) in enumerate(rows):
            if e==1 and any(1<p<-t and (-t)%p==0 for p in primes(T)):free|=1<<i
        assert free==1 and rows[0]==(1,1,-25)
    # All cross-end coincidences inside each unit value. The determinant fits below (2z)^2.
    matches=[]
    same=0
    assert D**2<2*z
    for group in units.values():
        for i,j in combinations(group,2):
            same+=1
            for l,r in [(i,j),(j,i)]:
                e,c,t=rows[l]
                f,d,u=rows[r]
                h=abs(c*u+(f-d)*t)
                assert 0<h<(2*z)**2
                for p in primes(2*z):
                    while h%p==0:h//=p
                if h>1:
                    assert h>2*z and all(h%p for p in range(2,isqrt(h)+1))
                    a=residue(c,t,h)
                    assert a==residue(f-d,-u,h) and a not in (0,h-6)
                    matches.append([l,r,h,a])

    primeset=[p for p in primes(baseline['last'][0]-1) if p>2*z]
    assert len(primeset)==185
    menu={}
    for p in primeset:
        classes=defaultdict(int)
        for i,(e,c,t) in enumerate(rows):
            for d,u in ([(c,t)] if e==1 else [(c,t),(e-c,-t)]):
                a=residue(d,u,p)
                if a not in (0,p-6):classes[a]|=1<<i
        menu[p]=dict(classes)
    # Assign each row 1/max size of a class containing it. Any class has total price <=1.
    from fractions import Fraction
    demand=[1]*len(rows)
    for opts in menu.values():
        for b in opts.values():
            k=b.bit_count()
            if k<=1:continue
            while b:
                low=b&-b
                i=low.bit_length()-1
                demand[i]=max(demand[i],k)
                b-=low
    dual=sum(Fraction(1,k) for i,k in enumerate(demand) if not free>>i&1)
    lb=-(-dual.numerator//dual.denominator)
    # Deterministic greedy, largest number of *new* rows, then smallest p, then smallest X residue.
    todo=(1<<len(rows))-1
    picks=[]
    if exact:
        picks,proof=optimal(menu,len(rows),baseline['last'],rows,free)
        lb=proof['min_count']
    while todo and not exact:
        gain,p,a=min((-(bits&todo).bit_count(),p,a) for p,d in menu.items() for a,bits in d.items())
        assert gain<0
        bits=menu.pop(p)[a]&todo
        todo^=bits
        picks.append([p,a,[i for i in range(len(rows)) if (bits>>i)&1]])
    controls=baseline['last']
    lower=(M*prod(primeset[:lb])*prod(controls)).bit_length()
    for p,a,paid in picks:
        x,M=put(x,M,a,p)
        for i in paid:
            e,c,t=rows[i]
            v=(c*(3*x+11)+t)//e
            assert v%p==0 or (e>1 and (3*x+11-v)%p==0)
    classes={}
    for mask in ['00','10','01']:
        y,Q=x,M
        for i,p in enumerate(controls):
            y,Q=put(y,Q,-6*(i//2) if mask[i//2]=='0' else 1,p)
        classes[mask]=hex(y)
    N=3*int(classes['00'],16)+11
    stats=dict(D=D,T=T,z=z,covered_pairs=baseline['covered_pairs'],last=controls,
               same_unit_pairs=same,shared_inside=matches,dual=str(dual),min_count=lb,min_bits=lower,
               paid_hist=dict(sorted(Counter(len(row[2]) for row in picks).items())),
               fresh=len(picks),bits=Q.bit_length(),N_bits=N.bit_length())
    if exact:stats.update(proof)
    if proper:stats.update(small_composite=[0,25,5])
    out=dict(**stats,rows=rows,picks=picks,classes=classes,modulus=hex(Q),
             N00=hex(N),remaining00=hex(N//4-1-stats['covered_pairs']))
    verify(out)
    print(stats)
    return out


if __name__=='__main__':
    if not __debug__:raise RuntimeError('use Python without -O')
    proper='--proper' in sys.argv
    exact='--exact' in sys.argv or proper
    raw=json.dumps(solve(exact,proper),separators=(',',':'))+'\n'
    path=Path(__file__).with_name('proper.json' if proper else 'optimal.json' if exact else 'share.json')
    if '--write' in sys.argv:path.write_text(raw)
    else:assert raw==path.read_text()
    print(sha256(raw.encode()).hexdigest()[:10])
