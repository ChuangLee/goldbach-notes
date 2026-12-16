"""Input-derived ramified quadratic test for small synthetic integers.

All calls to solve() take N and public size/cutoff parameters only. No prime
factors, trial-division result files or precomputed logarithms enter the solver.
"""
from fractions import Fraction
from math import gcd, isqrt, lcm, prod
from collections import defaultdict
from dataclasses import dataclass


def primes(limit):
    sieve = bytearray([1]) * (limit + 1)
    sieve[:2] = b"\0\0"
    for p in range(2, 1 + isqrt(limit)):
        if sieve[p]:
            sieve[p*p::p] = b"\0" * ((limit-p*p)//p+1)
    return [p for p, ok in enumerate(sieve) if ok]


def parameters(n):
    d=isqrt(8*n+108)
    if d*d!=8*n+108 or (d+10)%4:
        return None
    ell=(d+10)//4
    if ell<7 or any(ell%p==0 for p in primes(isqrt(ell))):
        return None
    if gcd(ell-4,n)!=1:
        return None
    m=(ell-1)*pow(ell-4,-1,n)%n
    assert (m*m-4*m+1)%n==0 and (m*m-ell*m+ell)%n==0
    return ell,m


def squarefree(x,base):
    """Sorted factorization of |x|, or None if zero, repeated or out of band."""
    x=abs(x)
    if not x:
        return None
    result=[]
    for p in base:
        if p*p>x:
            break
        if x%p==0:
            result.append(p)
            x//=p
            if x%p==0:
                return None
    if x>1:
        if x>base[-1]:
            return None
        result.append(x)
    return result


@dataclass
class Column:
    a:int
    b:int
    support:tuple
    bound:int

    @property
    def order(self):
        return self.bound,self.a+self.b,self.a,self.b


def support(side, factors, a,b):
    return [(side,p,a*pow(b,-1,p)%p) for p in factors]


def collect(n,A,B,ramified_aux=False):
    """One common scan of the same primitive pairs for the two models."""
    base=primes(B)
    ell,m=parameters(n)
    assert 2<=B<ell and A<ell
    initial=[p for p in base if n%p==0]
    assert not initial
    counts=dict(grid=A*A,primitive=0,early_gcd=0,side_two=0,anchor=0,rational=0)
    results=[[],[]]
    for b in range(1,A+1):
        for a in range(1,A+1):
            if gcd(a,b)!=1:
                continue
            counts["primitive"]+=1
            if gcd(a-b*m,n)!=1:
                counts["early_gcd"]+=1
                continue
            y=a*a-4*a*b+b*b
            if not ramified_aux and gcd(y,12)!=1:
                continue
            second=squarefree(y,base)
            if second is None:
                continue
            counts["side_two"]+=1
            f2=support(2,second,a,b)
            x=a*a-ell*b*(a-b)
            if gcd(x,ell*(ell-4))==1:
                first=squarefree(x,base)
                if first is not None:
                    assert gcd(x,y)==1
                    results[0].append(Column(a,b,tuple(support(1,first,a,b)+f2),
                                             max([1]+first+second)))
            g=(ell-4)*a-(ell-1)*b
            line=squarefree(g,base)
            if line is not None:
                upper=max([1]+line+second)
                results[1].append(Column(a,b,tuple([(0,1,0)]+[(0,p,0) for p in line if p!=2]+f2),
                                         upper))
    for i,name in enumerate(["anchor","rational"]):
        results[i].sort(key=lambda c:c.order)
        counts[name]=len(results[i])
    return results,counts


def core(columns,limit):
    """Drop columns forced to zero in any kernel vector by singleton rows."""
    sub=[x for x in columns if x.bound<=limit]
    while True:
        degrees=defaultdict(int)
        for x in sub:
            for row in x.support:
                degrees[row]+=1
        alive=[x for x in sub if all(degrees[row]>1 for row in x.support)]
        if len(alive)==len(sub):
            return sub,len(degrees)
        sub=alive


def profile(cols,B):
    out=[]
    for h in [4,8,16,32,64,128,256,384,512,640,768,896,1024,1536,2048,3072,B]:
        if h>B:
            continue
        sub,r=core(cols,h)
        if sub:out.append([h,len(sub),r,len(sub)-r])
    return out



def choose_core(columns,B,need=2):
    """Find a small prefix with at least two more columns than rows, if possible."""
    def take(n):
        if not n:
            return [],0
        return core(columns[:n],B)
    lo,hi=0,len(columns)
    chosen,rows=take(hi)
    if len(chosen)-rows>=need:
        # Deficit need not be monotone. Keep a known successful right endpoint.
        while hi>lo+1:
            mid=(lo+hi)//2
            reduced,d=take(mid)
            if len(reduced)-d>=need:
                chosen,rows,hi=reduced,d,mid
            else:
                lo=mid
    return chosen,rows,hi


def eliminate(cols):
    """Sparse integer row elimination. The only divisions are by exact gcds."""
    rows=defaultdict(dict)
    for i,col in enumerate(cols):
        for r in col.support:
            rows[r][i]=rows[r].get(i,0)+1
    adj=[set(c.support) for c in cols]
    eliminated=[]
    maxbits=0
    nonzero_ops=0
    while rows:
        row=min(rows,key=lambda r:(len(rows[r]),r))
        eq=rows.pop(row)
        pivot=min(eq,key=lambda j:(len(adj[j]),abs(eq[j]),j))
        v=eq[pivot]
        for j in eq:
            adj[j].remove(row)
        for target in sorted(adj[pivot]):
            g=rows[target]
            w=g[pivot]
            h=gcd(v,w)
            m1,m2=v//h,w//h
            updated={j:m1*c for j,c in g.items()}
            for j,c in eq.items():
                updated[j]=updated.get(j,0)-m2*c
            nonzero_ops+=len(updated)
            updated={j:c for j,c in updated.items() if c}
            h=gcd(*updated.values())
            if h>1:
                updated={j:c//h for j,c in updated.items()}
            for j in g.keys()-updated.keys():
                adj[j].remove(target)
            for j in updated.keys()-g.keys():
                adj[j].add(target)
            if updated:
                maxbits=max(maxbits,max(abs(x).bit_length() for x in updated.values()))
                rows[target]=updated
            else:
                del rows[target]
        assert not adj[pivot]
        eliminated.append((pivot,v,[(j,c) for j,c in eq.items() if j!=pivot]))
    free=sorted(set(range(len(cols)))-{i for i,_,_ in eliminated})
    def kernel():
        for j in free:
            ans={j:Fraction(1)}
            for pivot,v,terms in reversed(eliminated):
                s=sum(c*ans[t] for t,c in terms if t in ans)
                if s:
                    ans[pivot]=-Fraction(s,v)
            den=lcm(*(r.denominator for r in ans.values()))
            rel={i:int(c*den) for i,c in sorted(ans.items())}
            check=defaultdict(int)
            for i,c in rel.items():
                for row in cols[i].support:
                    check[row]+=c
            assert all(w==0 for w in check.values())
            yield rel
    stats=dict(rank=len(eliminated),nullity=len(free),max_bits=maxbits,
               integer_column_updates=nonzero_ops)
    return kernel(),stats


class CertifiedLog:
    """Fixed-point natural logs. The reported error bound is in units of 2^-p."""
    def __init__(self,bits):
        self.bits=bits
        self.scale=1<<bits
        self.length=(bits+2)//3+4
        self.error=16*self.length
        self.two=self._mantissa(2,1)

    def _mantissa(self,n,d):
        # 1 <= n/d <= 2, so t=(n-d)/(n+d) lies in [0,1/3].
        t=((n-d)*self.scale)//(n+d)
        t2=(t*t)>>self.bits
        term=t
        total=0
        for j in range(self.length):
            total+=term//(2*j+1)
            term=(term*t2)>>self.bits
        return 2*total

    def dyadic(self,x,shift):
        assert x>0
        k=x.bit_length()-1
        n=k-shift
        return n*self.two+self._mantissa(x,1<<k),(abs(n)+1)*self.error


def unit_exponent(cols,rel,T,C,offset):
    """Recover the power of theta-offset in the square of a unit product."""
    D=T*T-4*C
    assert D>0 and offset*offset-T*offset+C==1
    height=max(max(abs(cols[i].a),cols[i].b) for i in rel)
    bits=max(96,sum(abs(c) for c in rel.values()).bit_length()+64)
    for attempt in range(4):
        lg=CertifiedLog(bits)
        shift=bits+(height*height*(T+2)).bit_length()+8
        sqrt_floor=isqrt(D<<(2*shift))
        def value(a,b):
            assert b>=1
            # log |a-b theta| by replacing sqrt(D) with a close lower dyadic.
            x=abs(((2*a-b*T)<<shift)-b*sqrt_floor)
            lo,err=lg.dyadic(x,shift+1)
            return lo,err+1
        norm,eps=value(offset,1)
        s=e=0
        for i,c in rel.items():
            val,err=value(cols[i].a,cols[i].b)
            s+=2*c*val
            e+=2*abs(c)*err
        candidate=(2*s+norm)//(2*norm)
        if 2*(abs(s-candidate*norm)+e+abs(candidate)*eps)<norm-eps:
            return candidate,bits
        bits*=2
    raise ArithmeticError("unresolved unit exponent")


def unit_basis(columns,ell,m,n,B,model="anchor",max_vectors=24):
    required=3 if model=='anchor' else 2
    cols,h,used=choose_core(columns,B,required)
    iterator,stats=eliminate(cols)
    stats.update(retained=len(cols),support_rows=h,prefix_columns=used,
                 largest_retained_prime=max((c.bound for c in cols),default=0))
    chosen=[]
    processed=0
    for rel in iterator:
        if processed>=max_vectors:
            break
        processed+=1
        y,py=unit_exponent(cols,rel,4,1,0)
        if model in ('anchor','monic'):
            x,px=unit_exponent(cols,rel,ell,ell,1)
            left=m-1
        elif model=="rational":
            x=2*sum(c for i,c in rel.items()
                    if ((ell-4)*cols[i].a-(ell-1)*cols[i].b)%2==0)
            px=0
            left=2
        else:
            raise ValueError(model)
        assert pow(left,x,n)==pow(m,y,n)
        mass=sum(rel.values())
        row=[mass,x,y] if required==3 else [x,y]
        if not any(row):
            continue
        if chosen:
            u=chosen[0]["coordinates"]
            if len(chosen)==1 and all(u[i]*row[j]==u[j]*row[i] for i in range(required) for j in range(i)):
                continue
            if len(chosen)==2 and det3(u,chosen[1]["coordinates"],row)==0:
                continue
        chosen.append(dict(x=x,y=y,mass=mass,coordinates=row,bits=[px,py],terms=len(rel),
                           relation=[[cols[i].a,cols[i].b,c] for i,c in rel.items()]))
        if len(chosen)==required:
            break
    stats["vectors_checked"]=processed
    return chosen,stats


def chain(n,base,exponent):
    assert exponent>0 and pow(base,exponent,n)==1
    odd=exponent//(exponent&-exponent)
    x=pow(base,odd,n)
    steps=[]
    while odd<=exponent:
        u=gcd(x-1,n)
        steps.append([odd,x,u])
        if 1<u<n:
            return u,steps
        if x==1:
            break
        odd*=2
        x=x*x%n
    return None,steps


def det3(u,v,w):
    a,b,c=u
    d,e,f=v
    g,h,i=w
    return a*(e*i-f*h)-b*(d*i-f*g)+c*(d*h-e*g)


def solve_small(u,vectors):
    rows=[v["coordinates"] for v in vectors]
    if len(rows)!=len(u):
        return None
    def det(v):
        if len(u)==3:
            return det3(*v)
        return v[0][0]*v[1][1]-v[0][1]*v[1][0]
    D=det(rows)
    assert D
    coef=[Fraction(det(rows[:j]+[u]+rows[j+1:]),D)
          for j in range(len(rows))]
    Q=lcm(*(c.denominator for c in coef))
    v=[int(Q*c) for c in coef]
    assert [sum(v[j]*r[i] for j,r in enumerate(rows)) for i in range(len(u))]==[Q*x for x in u]
    return v,Q,D


def ordinary_only(n,m,vectors,model):
    from itertools import combinations
    for v,w in combinations(vectors,2):
        t=abs(v["x"]*w["y"]-v["y"]*w["x"])
        if t:
            first=(2 if model=="rational" else m-1)
            alt1,_=chain(n,first,t)
            alt2,_=chain(n,m,t)
            return dict(abs_determinant=t,first_base=first,
                        determinant_first=alt1,determinant_m=alt2)
    return {"abs_determinant":0}


def extract(n,m,ell,vectors,model):
    target={"anchor":[1,1,2],"monic":[1,2],"rational":[1,3]}[model]
    alt=ordinary_only(n,m,vectors,model)
    solved=solve_small(target,vectors)
    if not solved:
        return {"status":"rank short","ordinary_only":alt}
    scaled,Q,D=solved
    E=2*Q
    assert pow(ell,E,n)==1
    if model!="rational":
        assert pow(ell,Q,n)==1
    factor,path=chain(n,ell,E)
    return dict(status=("split" if factor else "order only"),factor=factor,
                determinant=D,scaled_solution=scaled,Q=Q,
                exponent=E,chain=path,ordinary_only=alt)


def solve(n,A=560,B=4096,certificate=False):
    params=parameters(n)
    if not params:
        return {"N":n,"status":"outside family"}
    ell,m=params
    data=dict(N=n,ell=ell,m=m,A=A,B=B)
    cols,counts=collect(n,A,B)
    data["scan"]=counts
    for model,index in [("anchor",0),("monic",0),("rational",1)]:
        vectors,stats=unit_basis(cols[index],ell,m,n,B,model)
        test=extract(n,m,ell,vectors,model)
        if not certificate:
            for v in vectors:
                del v["relation"]
        data[model]=dict(stats=stats,vectors=vectors,result=test)
    return data


if __name__=="__main__":
    import json,sys
    inputs=[int(s) for s in sys.argv[1:]] or [2008595214911]
    print(json.dumps([solve(n) for n in inputs],indent=2))
