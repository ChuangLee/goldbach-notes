"""Two positive Euler products. Standard Python, O(max N) memory."""
import math, json, sys
from collections import defaultdict
from array import array
from pathlib import Path
from fractions import Fraction

CENTERS=[80080,100002,200016,261976,524288,1000002,1501500,2000030,4000000,5000050]
def sieve(B):
    least=array('I',range(B+1))
    for p in range(2,math.isqrt(B)+1):
        if least[p]==p:
            for k in range(p*p,B+1,p):
                if least[k]==k:
                    least[k]=p
    return least
def prepare(B,least):
    count=bytearray(B+1)
    mult=bytearray(B+1)
    prod=array('d',[1.])*(B+1)
    for n in range(2,B+1):
        p=least[n]; k=n//p
        count[n]=count[k]+1
        mult[n]=1+(mult[k] if least[k]==p else 0)
        prod[n]=prod[k]*math.log(p)/mult[n]
    return count,prod

def row(N,mode,count,prod):
    lo,hi=N//4+1,N//3
    L=math.log(N)
    right=array('I',range(N-lo,N-hi-1,-1))
    modulus=30 if mode=='empty' else 210
    pairs=defaultdict(list)
    for i in range(lo,hi+1):
        pairs[i%modulus].append(i-lo)
    moves=0
    if mode=='rotate':
        for ids in pairs.values():
            seq=[right[k] for k in ids]
            change=seq[1:]+seq[:1]
            for k,z in zip(ids,change):
                right[k]=z
    if mode in ('empty','min210'):
        for ids in pairs.values():
            gold=[i for i in ids if count[i+lo]==count[right[i]]==1]
            nil=[i for i in ids if count[i+lo]>1 and count[right[i]]>1]
            if mode=='empty': assert len(nil)>=len(gold)
            for i,j in zip(gold,nil):
                right[i],right[j]=right[j],right[i]
                moves+=1
    layers=defaultdict(list)
    exact=0
    for i,x in enumerate(right):
        a=lo+i
        assert (N-a-x)%modulus==0
        k=count[a]+count[x]
        exact+=k==2
        layers[k].append(prod[a]*prod[x]/L**k)
    if mode=='empty': assert not exact
    C={k:math.fsum(v) for k,v in layers.items()}
    def Z(t): return math.fsum(v*t**k for k,v in C.items())
    def est(m):
        return math.fsum((-1)**(j-1)*math.comb(m,j)*(m/j)**2*Z(j/m) for j in range(1,m+1))
    def direct(m):
        def hit(k):
            return sum((-1)**j*math.comb(m,j)*(m-j)**k for j in range(m+1))/m**k
        return C.get(2,0)+(-1)**(m-1)*math.fsum(v*hit(k-2) for k,v in C.items() if k>2)
    for m in range(1,7):
        a,b=est(m),direct(m)
        assert abs(a-b)<1.e-9*max(1,Z(1))
        assert (a-C.get(2,0))*(-1)**(m-1)>-1.e-9*max(1,Z(1))
    return dict(N=N,mode=mode,modulus=modulus,window=[lo,hi],swaps=moves,G=exact,weighted_G=C.get(2,0),
                Zhalf=Z(.5),Z=Z(1),doubling=Z(1)/Z(.5),
                derivative=math.fsum(k*v for k,v in C.items())/Z(1),
                lower2=est(2),lower4=est(4),upper5=est(5),lower6=est(6),
                frequencies={str(k):len(v) for k,v in sorted(layers.items())},
                mass={str(k):v for k,v in sorted(C.items())})

def bench():
    terms=[(k,Fraction(1,math.factorial(k)*math.factorial(k-1))) for k in range(1,31)]
    def val(z):return sum(a*z**k for k,a in terms)
    def d(z):return sum(k*a*z**(k-1) for k,a in terms)
    def pair(z):return val(z)**2
    def cp(z):return (pair(z)+pair(-z))/2
    def cm(z):return (pair(z)-pair(-z))/2
    T=Fraction(1,2)
    return dict(ordinary=float(pair(1)/pair(T)),positive_derivative=float(2*d(1)/val(1)),
                total_odd=float(cm(1)/cm(T)),total_even=float(cp(1)/cp(T)),
                single_ratio=float(val(1)/val(T)),single_derivative=float(d(1)/val(1)),
                single_imag=val(1j).imag,
                one_sided_tail=float(4*sum(a for k,a in terms if k>=5 and k%4==1)))

if __name__=='__main__':
    B=max(CENTERS)
    least=sieve(B)
    count,prod=prepare(B,least)
    rows=[]
    for N in CENTERS:
        for mode in ('real','rotate','min210','empty'):
            r=row(N,mode,count,prod)
            rows.append(r)
            print(N,mode,r['G'],round(r['doubling'],5),round(r['derivative'],5),round(r['lower2'],3))
    result=dict(benchmark=bench(),rows=rows)
    target=Path(__file__).with_name('pulse.json')
    if '--verify' in sys.argv:
        stored=json.loads(target.read_text())
        for a,b in zip(rows,stored['rows'],strict=True):
            for k,v in a.items():
                if isinstance(v,float):
                    assert abs(v-b[k])<1.e-8*max(1,abs(v))
                elif k=='mass':
                    assert set(v)==set(b[k])
                    assert all(abs(val-b[k][j])<1.e-8*max(1,abs(val)) for j,val in v.items())
                else:
                    assert v==b[k]
    else:
        target.write_text(json.dumps(result,indent=2)+'\n')
    print(bench())
