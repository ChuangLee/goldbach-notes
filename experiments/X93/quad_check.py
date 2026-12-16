"""Exact exponent and complete-sum checks for QUAD.md. Python 3.9+, no packages."""
from fractions import Fraction as F
from itertools import product
from math import gcd, prod
from functools import lru_cache
import json

def margins(x,d,t):
    x,d,t=map(F,(x,d,t))
    k=x-t
    j=2*x-d-1+t
    beta=3*x-d/2-1-t
    sigma=min(k/4,(j-d/2)/4,d/10)
    assert 2*k+j-(2*x-d)/2==beta
    assert (j-d/2)/4-beta==(3+5*t-10*x+d/2)/4
    assert k-(x-d)==d-t and 3*k-x==2*x-3*t
    m=min(t-d,3*t-2*x,sigma-beta)
    return dict(x=str(x),d=str(d),t=str(t),k=str(k),j=str(j),old=str(-beta),
                sigma=str(sigma),margin2=str(m),closes=(j>d/2 and m>0))

@lru_cache(None)
def factors(n):
    p=2
    out=[]
    while p*p<=n:
        e=0
        while not n%p:
            e+=1
            n//=p
        if e:out.append((p,e))
        p+=1
    if n>1:out.append((n,1))
    return tuple(out)

@lru_cache(None)
def units(c):
    return [(s,pow(s,-1,c)) for s in range(1,c+1) if gcd(s,c)==1]

def rank(M,p):
    A=[row[:] for row in M]
    n,m=len(A),len(A[0]); k=0
    for j in range(m):
        i=next((i for i in range(k,n) if A[i][j]%p),None)
        if i is None:continue
        A[k],A[i]=A[i],A[k]
        z=pow(A[k][j],-1,p)
        A[k]=[(u*z)%p for u in A[k]]
        for i in range(k+1,n):
            f=A[i][j]
            A[i]=[(a-f*b)%p for a,b in zip(A[i],A[k])]
        k+=1
        if k==n:break
    return k

@lru_cache(None)
def field(c):
    # Exact arithmetic by sending a c-th root of unity to a primitive root of order c.
    k=1
    while len(factors(k*c+1))!=1 or factors(k*c+1)[0][1]!=1:k+=1
    p=k*c+1
    if c==1:return p,1
    for u in range(2,p):
        z=pow(u,k,p)
        if all(pow(z,c//f,p)!=1 for f,e in factors(c)):
            return p,z
    raise AssertionError()

def crt_test():
    stats=dict(cases=0,angles=0,local_good=0,shared_q=0,shared_r=0,
               all_three=0,bad_rank_tests=0,nontrivial_rank=0,rank_sharp=0,
               normalized_matrices=0,zero_D=0,good_D=0,partial_bad_D=0)
    cases=[(r,q1,q2,a) for r in (5,7,9,10,15,21,25,35,45,70,105)
            for q1,q2 in ((2,3),(3,3),(4,6),(6,4),(3,5),(5,2),(2,4))
            for a in (1,6)]
    U=(-3,-2,-1,1,2,3)
    for r,q1,q2,a in cases:
        C=r*q1*q2
        P=prod(p for p,e in factors(r) if e==1 and (2*a*q1*q2)%p)
        W=r//P; L=W*q1*q2
        for h in (1,3,5,7,11):
            delta=gcd(h,P);l=h//delta; F0=P//delta
            assert gcd(F0,L*delta*l)==gcd(L,delta)==1
            stats['cases']+=1
            stats['shared_q']+=gcd(q1,q2)>1
            stats['shared_r']+=gcd(r,q1*q2)>1
            stats['all_three']+=L>1 and delta>1 and F0>1
            parts=[L,delta]+[p for p,e in factors(F0)]
            for u,v in ((1,1),(2,-1),(-1,3)):
                z=u*q2-v*q1
                for s,si in units(C):
                    # Equality before taking the m Fourier transform.
                    assert (a*z*si-a*u*q2*pow(s,-1,r*q1)+a*v*q1*pow(s,-1,r*q2))%C==0
                    rhs=0
                    for c in parts:
                        lam=pow(C//c,-1,c)
                        b=lam*(a*z*si+h*s)
                        if c>1 and F0%c==0:
                            y=(lam*h*s)%c
                            b2=(a*delta*lam**2*z*l*pow(y,-1,c)+y)%c
                            assert b%c==b2
                            stats['local_good']+=1
                        if c==delta:
                            assert (b-lam*a*u*q2*si+lam*a*v*q1*si)%c==0
                        rhs+=b*(C//c)
                    assert (a*z*si+h*s-rhs)%C==0
                    stats['angles']+=1
            p,zeta=field(L)
            lam=pow(P,-1,L)
            roots=[pow(zeta,j,p) for j in range(L)]
            values={}
            def entry(u,v):
                z=(u*q2-v*q1)%L
                if z not in values:
                    values[z]=sum(roots[(lam*(a*z*si+h*s))%L] for s,si in units(L))%p
                return values[z]
            B=[[entry(u,v) for v in U] for u in U]
            b=rank(B,p); bound=W*gcd(q1,q2)
            assert b<=bound
            stats['bad_rank_tests']+=1
            stats['nontrivial_rank']+=bound<len(U)
            stats['rank_sharp']+=b==bound
            if F0>1:
                stats['normalized_matrices']+=1
                for u1,u2,v1,v2 in product(U[:4],repeat=4):
                    Z=[u*q2-v*q1 for u,v in product((u1,u2),(v1,v2))]
                    D=prod(Z)*prod(z-w for i,z in enumerate(Z) for w in Z[:i])
                    if not D:
                        stats['zero_D']+=1
                        continue
                    for p,e in factors(F0):
                        if D%p:
                            assert 0 not in [z%p for z in Z] and len({z%p for z in Z})==4
                    stats['good_D']+=gcd(F0,D)==1
                    stats['partial_bad_D']+=1<gcd(F0,D)<F0
    return stats


def q_margins(x,d,t):
    x,d,t=map(F,(x,d,t))
    k=x-t
    j=2*x-d-1+t
    beta=3*x-d/2-1-t
    later=min(k,d)/4-max(2*d-x,F(0))/2
    m=min(t-d,3*t-2*x,later-beta)
    if d==x/2:
        assert later-beta==min((4+3*t-10*x)/4,(8+8*t-21*x)/8)
    return dict(x=str(x),d=str(d),t=str(t),j=str(j),sigma=str(later),
                margin2=str(m),closes=(j>0 and m>0))

def local_moment():
    # Compare exactly in Z[X]/(1+X+...+X^(p-1)), no floating-point sums.
    out={}
    for p in (3,5,7,11,13):
        inv=[0]+[pow(i,-1,p) for i in range(1,p)]
        def kl(z):
            counts=[0]*p
            for s in range(1,p):counts[(z*s+inv[s])%p]+=1
            return counts
        def mult(A,B):
            C=[0]*p
            for i,x in enumerate(A):
                if not x:continue
                for j,y in enumerate(B):
                    C[(i+j)%p]+=x*y
            return C
        Kl=[kl(i) for i in range(p)]
        pair=[[mult(x,y) for y in Kl] for x in Kl]
        maxroots=maxvalue=checking=0
        for u2,v2 in product(range(p),repeat=2):
            # Normalize the two differences to 1, using the free y_1,y_2.
            u1=(u2+1)%p;v1=(v2+1)%p
            U=(-u2)%p;V=(-v2)%p
            roots=value=0
            for w,z in [(1,k) for k in range(p)]+[(0,1)]:
                a,b,c,d=z,(U*w-z)%p,(V*w-z)%p,((1-U-V)*w+z)%p
                assert (u1*(a+b)+u2*(c+d))%p==0
                assert (v1*(a+c)+v2*(b+d))%p==0
                num=(U*w*(V*w-z)*((1-U-V)*w+z)+(1-U)*w*z*(U*w-z))%p
                if not num:roots+=1
                if 0 in (a,b,c,d):continue
                assert num==(inv[a]+inv[b]+inv[c]+inv[d])*a*b*c*d%p
                value+=p-1 if num==0 else -1
            assert roots<=3 and abs(value)<=3*p
            maxroots=max(maxroots,roots);maxvalue=max(maxvalue,abs(value))
            raw=[0]*p
            for x,y in product(range(p),repeat=2):
                a,b,c,d=[(x*u-y*v)%p for u,v in product((u1,u2),(v1,v2))]
                C=mult(pair[a][b],pair[c][d])
                for i,z in enumerate(C):raw[i]+=z
                checking+=1
            assert len(set(raw[1:]))==1
            assert raw[0]-raw[1]==p*p*value
        out[p]=dict(tuples=p*p,outputs=checking,maxroots=maxroots,maxabs=maxvalue)
    return out

def fibers():
    out={}
    for G in (3,5,7,9,11,13,21,25,27,35,45,49,63,81,91,105,121,125):
        counts={}
        c=2
        for (q1,x),(q2,y) in product(units(G),repeat=2):
            a=c*x*x*y%G;b=c*x*y*y%G
            assert (a*q1-b*q2)%G==0
            counts[a,b]=counts.get((a,b),0)+1
        assert max(counts.values())<=3**len(factors(G))
        out[G]=dict(domain=len(units(G))**2,image=len(counts),max_fiber=max(counts.values()))
    return out


def mix_margins(x,d,t):
    x,d,t=map(F,(x,d,t))
    k=x-t; j=2*x-d-1+t
    assert 0<k<=d and 0<j<=d
    m=min(k,d)
    sig=min(m/4,(m+2*(x-d)+min(j,d)-2*d)/8)
    beta=3*x-d/2-1-t
    margin=min(t-d,3*t-2*x,sig-beta)
    assert sig-beta==min((4+3*t-11*x+2*d)/4,(7+8*t-19*x-d)/8)
    return dict(x=str(x),d=str(d),t=str(t),j=str(j),sigma=str(sig),
                margin2=str(margin),closes=margin>0)

def image_variance():
    # M0 is projection onto the cubic class of y1*y2. Use exact character
    # orthogonality throughout, and verify collisions via the scale symmetry.
    from collections import Counter
    stats=dict(cases=0,triples=0,with_cubic=0,nonconstant_main=0,
               one_nonprincipal=0,both_nonprincipal=0,max_cubic=0)
    sq=lambda counts:sum(v*v for v in counts.values())
    for G in (3,5,7,9,13,19,21,25,27,31,35,45,49,63,91):
        U=[i for i,j in units(G)]
        phi=len(U)
        cubes={pow(i,3,G) for i in U}
        nclass=phi//len(cubes)
        label={i:min(i*c%G for c in cubes) for i in U}
        assert nclass<=3**len(factors(G))
        stats['max_cubic']=max(stats['max_cubic'],nclass)
        for Q,Y in product((1,max(2,G//3),G//2,G),(1,max(2,G//3),G)):
            qs=[q for q in range(Q+1,2*Q+1) if gcd(q,G)==1]
            ls=[l for l in range(1,Y+1) if gcd(l,G)==1]
            if not qs:continue
            M=Counter()
            N=Counter()
            for l,x in product(ls,qs):
                N[l*pow(x,-3,G)%G]+=1
                for y in qs:
                    i=l*pow(x*x*y,-1,G)%G
                    k=l*pow(x*y*y,-1,G)%G
                    assert label[i*k%G]==label[l*l%G]
                    M[i,k]+=1
            # Each collision rescales x,y,l by a,a,a^3.
            qset={x%G for x in qs}; lset=set(ls)
            collisions=sum((sum(a*x%G in qset for x in qs))**2 *
                            sum(a**3*l%G in lset for l in ls) for a in U)
            assert collisions==sq(M)
            by_class=Counter(label[l*l%G] for l in ls)
            by_output=Counter()
            for (i,k),v in M.items():by_output[label[i*k%G]]+=v
            assert by_output==Counter({k:len(qs)**2*v for k,v in by_class.items()})
            all_f=phi**2*sq(M)
            both=nclass*len(qs)**4*sq(by_class)
            first=phi*len(qs)**2*sq(N)
            neither=all_f-2*first+both
            assert neither>=0 and first>=both>=sum(M.values())**2
            proj_err=sum((phi**2*M[i,k]-nclass*by_output[label[i*k%G]])**2
                         for i,k in product(U,repeat=2))
            assert proj_err==phi**2*(all_f-both)
            stats['cases']+=1
            stats['triples']+=sum(M.values())
            stats['with_cubic']+=nclass>1
            stats['nonconstant_main']+=both>sum(M.values())**2
            stats['one_nonprincipal']+=first>both
            stats['both_nonprincipal']+=neither>0
    return stats


def oct_margins(x,d,t):
    x,d,t=map(F,(x,d,t))
    k=x-t; j=2*x-d-1+t
    assert d/4<=k<=d and 0<j<=d
    m=min(k,d)
    sig=min(m/4,(min(2*k,d/2)+2*(x-d)+min(j,d)-2*d)/8)
    beta=3*x-d/2-1-t
    margin=min(t-d,3*t-2*x,sig-beta)
    assert sig-beta==min((4+3*t-11*x+2*d)/4,(14+18*t-40*x-d)/16)
    return dict(x=str(x),d=str(d),t=str(t),j=str(j),sigma=str(sig),
                margin2=str(margin),closes=margin>0)

def octagons():
    from collections import Counter
    counts=Counter()
    for K in (2,3,4):
        U=(-2,-1,1,2)[:K]
        good=both=matched=0
        for x in product(U,repeat=8):
            a,b,c,d,e,f,g,h=x
            P=Counter(list(product((a,b),(c,d)))+list(product((e,f),(g,h))))
            even=all(n%2==0 for n in P.values())
            paired=(a==b or c==d) and (e==f or g==h)
            same=(a!=b and c!=d and {a,b}=={e,f} and {c,d}=={g,h})
            assert even==(paired or same)
            good+=not even;both+=paired;matched+=same
        assert both==(2*K**3-K*K)**2
        assert matched==4*(K*(K-1))**2
        counts[K]=dict(tuples=K**8,paired=both,matched=matched,odd=good)
    return dict(counts)

if __name__=="__main__":
    tests=[margins(x,d,'.4') for x,d in (('.510','.250'),('.510','.260'),('.512','.250'),
                                         ('.5125','.250'),('.513','.250'))]
    assert [z['closes'] for z in tests]==[True,True,True,False,False]
    assert [z['margin2'] for z in tests][:4]==['1/160','3/400','1/800','0']
    extra=[q_margins(x,d,'.4') for x,d in (('.510','.250'),('.510','.260'),('.515','.250'),('.518','.259'),
                                          ('.519','.2595'),('.520','.260'),('.521','.2605'))]
    assert [q['closes'] for q in extra]==[True]*5+[False]*2
    assert extra[4]['margin2']=='1/400' and extra[5]['margin2']=='0'
    mix=[mix_margins(x,d,'.4') for x,d in (('.522','.273'),('.5224','.2734'),
                                         ('128/245','67/245'),('.523','.274'))]
    assert [z['closes'] for z in mix]==[True,True,False,False]
    assert mix[0]['margin2']=='1/1000' and mix[2]['margin2']=='0'
    eight=[oct_margins(x,d,'.4') for x,d in (('.523','.277'),('34/65','18/65'),('.5231','.277'))]
    assert [z['closes'] for z in eight]==[True,False,False]
    assert eight[0]['margin2']=='3/16000' and eight[1]['margin2']=='0'
    print(json.dumps(dict(parameters=tests,integers=crt_test(),extended=extra,
                          eighth=eight,octagons=octagons(),
                          mixed=mix,images=image_variance(),
                          projective=local_moment(),cubic=fibers()),indent=2))
