"""Buchstab layer model in units H=S(N)N/log(N)^2. Values in this module carry grade d."""
from functools import lru_cache
from fractions import Fraction
import math
import numpy as np
from scipy.integrate import solve_ivp, quad
from model import Program, atoms, cell_table, BRACKETS

@lru_cache(maxsize=1)
def buchstab():
    pieces={}; values={1:np.r_[0.,1.,np.zeros(6)]}
    for i in range(1,8):
        def rhs(v,y):
            dy=np.zeros(8)
            if i>=2:
                dy[2:]=pieces[i-1](v-1)[1:-1]/(v-1)
            return dy
        s=solve_ivp(rhs,(i,i+1),values[i],method='DOP853',dense_output=True,rtol=2e-13,atol=2e-14)
        pieces[i]=s.sol; values[i+1]=s.y[:,-1]
    return {u:c[:u] for u,c in values.items() if u>=3}


def sieve_density(a,u,upper):
    # Dimension-one linear sieve f,F (beta=2); range s<=4.
    s=a*u/10
    if upper:
        v=2. if s<=3 else 2+2*quad(lambda x:math.log(x-2)/(x-1),3,s)[0]
    else:
        v=2*math.log(s-1) if s>2 else 0.
    return v*u/s


def moments(atom,u):
    tag,*arg=atom; c=buchstab()[u]
    if tag in BRACKETS:
        upper=tag.endswith('U')
        v=sieve_density(arg[0],u,upper)*(-1 if upper else 1)
        return (v/2 if tag.startswith('P') else v),0.
    if tag in ('lambda','twheel'): return 0.,0.
    if tag=='D' and arg[0]:
        v=float(c@(-float(Fraction(arg[1])))**np.arange(u))
        return v,abs(v)
    if tag=='C':
        v=float(c[arg[1]]) if arg[1]<u else 0.
        return v,v
    raise KeyError(atom)


def fixed_limit(program,u):
    gain=cost=0.
    for key,coeff in program:
        val,err=moments(tuple(key),u)
        x=float(Fraction(coeff)); gain+=x*val; cost+=abs(x)*err
    return {'gain_per_H':gain,'load_per_H':cost,'delta':max(0.,gain/cost) if cost else None}


def optimized_limit(a,b,u,ts,classes):
    # A homogeneous H-scale LP. Costs and gains at a single density row make
    # the fractional problem linear after setting the independent load <=1.
    from scipy.optimize import linprog
    cfg=(tuple(classes),a,b,u,tuple(ts)); at=[x for x in atoms(cfg) if x[0] not in ('wheel','one')]
    at=[x for x in at if x[0]!='twheel']  # together with its unrestricted wheel base
    if not at: return 0.
    rows=cell_table(tuple(at),a,min(a,b) if b is not None else -1,u)
    v=np.array([row[:-1] for row in rows if not row[-1]],dtype=float)
    g,e=map(np.array,zip(*(moments(x,u) for x in at))); n=len(at)
    A=np.vstack([np.c_[v,np.zeros_like(v)],np.c_[np.eye(n),-np.eye(n)],np.c_[-np.eye(n),-np.eye(n)],np.r_[np.zeros(n),e]])
    bounds=[(0,None) if x[0] in BRACKETS else (None,None) for x in at]+[(0,None)]*n
    r=linprog(np.r_[-g,np.zeros(n)],A_ub=A,b_ub=np.r_[np.zeros(len(A)-1),1.],bounds=bounds,method='highs')
    if r.status==3: return 'inf'
    if not r.success: raise RuntimeError(r.message)
    return max(0.,-float(r.fun))
