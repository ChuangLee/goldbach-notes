"""X25. Exact local certificates for the X22 reciprocal cofactor graph.

The upper and lower density estimates are separate analytic questions.
A rectangle uses four positive cofactors and eight prime labels in row order.
"""
import argparse
from fractions import Fraction as Q
import importlib.util
import itertools
import json
from math import gcd, prod
from pathlib import Path

here = Path(__file__).parent
spec = importlib.util.spec_from_file_location('inverse22',here.parent/'X22'/'inverse.py')
inv = importlib.util.module_from_spec(spec)
spec.loader.exec_module(inv)


def matrices(q,r):
    a,b,c,d = q
    A,B,C,D = r
    return [[a,0,A,0],[b,0,0,B],[0,c,C,0],[0,d,0,D]]


def determinant(matrix):
    if not matrix:
        return 1
    return sum((-1)**j*x*determinant([row[:j]+row[j+1:] for row in matrix[1:]])
               for j,x in enumerate(matrix[0]) if x)


def minors(q,r):
    """Use minus the ordinary determinant, consistently on all columns."""
    m = matrices(q,r)
    nums = [-determinant([row[:j]+[1]+row[j+1:] for row in m]) for j in range(4)]
    return -determinant(m), nums


def primitive(q,r):
    """The unique candidate with gcd of the four positive cofactors equal to 1."""
    delta,nums = minors(q,r)
    if not delta:
        raise ValueError('zero determinant: use the common sum parameterization')
    g = gcd(*nums)
    if abs(delta)%g or any(x*delta<=0 for x in nums):
        raise ValueError('no positive integral primitive candidate')
    return dict(N=abs(delta)//g, vertices=[abs(x)//g for x in nums],q=list(q),r=list(r))


def lift(q,v,h):
    """N=(a+d)v+ac h. Arithmetic only; pass result to inspect for graph tests."""
    a,b,c,d = q
    if a+d!=b+c or len(set(q))!=4 or not h:
        raise ValueError('need two different splits with four labels and nonzero h')
    return dict(N=(a+d)*v+a*c*h, vertices=[v+c*h,v+a*h,v,v+(a-b)*h],
                q=list(q),r=[d,c,b,a])


def fixed_sum(N,q,j):
    """Vary h at fixed N. Primality, range and local obstructions are checked later."""
    a,b,c,d = q
    S = a+d
    h = N*pow(a*c,-1,S)%S+j*S
    return lift(q,(N-a*c*h)//S,h)


def patterns():
    """Match the factors of adBC to bcAD when rows of q and columns of r vary."""
    # Strings in this function are positions, not prime values.
    forbidden = {'a':'bA','d':'cD','B':'bD','C':'cA'}
    return [dict(zip('adBC',p)) for p in itertools.permutations('bcAD')
            if all(y not in forbidden[x] for x,y in zip('adBC',p))]


def local_mark(N,u,q):
    if not (q**24>N and inv.mirror.power_le(q,10**6,N,499999)):
        raise ValueError('label exponent outside X22')
    # A nonleast label requires a proper smaller prime factor in the cofactor.
    r = next((p for p in range(2,q) if u%p==0),None)
    if r is None or r==u:
        raise ValueError('not a nonleast label')
    if q*q*r**24>N:
        return 'C'
    if q*q*r**48>N:
        return 'B'
    raise ValueError('least factor outside both cuts')


def inspect(N,vertices,q,r,marks=True):
    """Check all four edges, including inverse, gcd, inequalities and labels."""
    if (len(vertices)!=4 or len(q)!=4 or len(r)!=4 or
            not all(type(v) is int for v in [N,*vertices,*q,*r])):
        raise ValueError('need N and three length-four integer lists')
    x,y,v,w = vertices
    if N<4 or N%2 or x==y or v==w or min(vertices)<=1 or min(vertices)**2<=N:
        raise ValueError('invalid vertices')
    if not all(inv.mirror.sieve.prime(p) and p*p<N for p in set(q)|set(r)):
        raise ValueError('invalid prime label')
    slots = []
    observed = [[],[],[],[]]
    for i,(l,k) in enumerate(itertools.product(range(2),range(2,4))):
        u,t = vertices[l],vertices[k]
        n = u*q[i]
        if n+t*r[i]!=N or gcd(n,N)!=1 or inv.recover(N,u,t)!=(q[i],r[i]):
            raise ValueError('inconsistent reciprocal pair')
        slots.append(n)
        if marks:
            for j,p in ((l,q[i]),(k,r[i])):
                observed[j].append((p,local_mark(N,vertices[j],p)))
    delta,nums = minors(q,r)
    a,b,c,d = q
    A,B,C,D = r
    if delta!=a*d*B*C-b*c*A*D or delta%N or nums!=[u*(delta//N) for u in vertices]:
        raise ArithmeticError('determinant identity failed')
    result = dict(N=N,vertices=list(vertices),q=list(q),r=list(r),slots=slots,
                  delta=delta,k=delta//N)
    if delta:
        if gcd(*nums)!=abs(delta//N) or (delta//N)%2 or primitive(q,r)['vertices']!=list(vertices):
            raise ArithmeticError('incorrect primitive divisor')
        result.update(kind='nonzero',minors=nums)
    elif len(set(slots))==1:
        result.update(kind='single')
    else:
        if a==b or (w-v)%(a-b):
            raise ArithmeticError('no integral step')
        h=(w-v)//(a-b)
        if lift(q,v,h)!=dict(N=N,vertices=list(vertices),q=list(q),r=list(r)) or len(set(slots))!=4:
            raise ArithmeticError('missed a crossed shape')
        result.update(kind='crossed',S=a+d,h=h)
    if marks:
        words = [''.join(t for _,t in sorted(row)) for row in observed]
        if not set(words)<={'BB','BC','CC'}:
            raise ArithmeticError('label order')
        result.update(words=words,cycle_sign=(-1)**words.count('BC'))
    return result


def budget():
    """Rational inequalities only. No analytic input is proved by this check."""
    beta = Q(8522,1000)
    z = Q(22,100)
    low,high = Q(4,24),Q(5,24)
    length = 3-4*Q(24,100)
    assert high/2 < Q(12,100) < Q(13,100) < low < high < z < Q(23,100)
    assert length/beta>z
    err = Q(1,2)+2*Q(1,10)+Q(1,20)
    main = 2*Q(95,100)-1
    assert err<main
    return dict(forced_patterns=3**4,negative_patterns=sum(
        t.count('BC')%2 for t in itertools.product(('BB','BC','CC'),repeat=4)),
        log_exponent_by_switches=[7+j for j in range(5)],
        lower_sieve_level=str(length),required=str(beta*z),
        inverse_box_error_exponent=str(err),inverse_box_main_exponent=str(main),
        nonzero_log_saving=str(1-4*Q(1,8)))


def report():
    q=[13,19,37,43]
    return dict(budget=budget(),matching=patterns(),examples=[
        inspect(**lift(q,261,2)),
        inspect(**lift(q,261+210*prod(q)*97781,2)),
        inspect(**primitive([7,11,13,31],[29,17,41,23]))])


if __name__=='__main__':
    parser=argparse.ArgumentParser(description=__doc__)
    cmd=parser.add_mutually_exclusive_group()
    cmd.add_argument('--check',type=argparse.FileType('r'))
    cmd.add_argument('--primitive',type=int,nargs=8)
    cmd.add_argument('--lift',type=int,nargs=6)
    args=parser.parse_args()
    if args.check:
        result=inspect(**json.load(args.check))
    elif args.primitive:
        result=inspect(**primitive(args.primitive[:4],args.primitive[4:]))
    elif args.lift:
        result=inspect(**lift(args.lift[:4],*args.lift[4:]))
    else:
        result=report()
    print(json.dumps(result,indent=2))
