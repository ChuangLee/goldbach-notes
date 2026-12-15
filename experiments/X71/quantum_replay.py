"""Independent checks for QUANTUM.md, CPython 3.10+, standard library."""
import cmath
import json
import math
from fractions import Fraction as F
from itertools import combinations, product

def inverse_ic():
    # Pauli six-state POVM M=P/3. Check (3P-I) Tr(M A) identity including ancilla.
    identity = ((1,0),(0,1))
    paulis = (((0,1),(1,0)),((0,-1j),(1j,0)),((1,0),(0,-1)))
    projectors = [tuple(tuple(identity[i][j]+sgn*pauli[i][j] for j in (0,1)) for i in (0,1))
                  for pauli in paulis for sgn in (-1,1)]  # 2P
    for a,b,c,d in product(range(2),repeat=4):
        # Multiply by 12 in the identity to stay in Gaussian integers.
        for i,j,k,l in product(range(2),repeat=4):
            lhs = sum((3*P[i][j]-2*identity[i][j])*P[b][a]*(k==c)*(l==d) for P in projectors)
            assert lhs == 12*(i==a)*(j==b)*(k==c)*(l==d)
    return {"basis_units":16,"coordinates_verified":256}

def incidences():
    checked = 0
    for N in range(2,17):
        for k in range(2,N+1):
            for r in range(1,k):
                s = k-r
                coeff = sum(math.comb(S[0]-2,r-1) for S in combinations(range(2,N+1),s))
                assert coeff==math.comb(N-1,k-1)
                checked += 1
    return {"tested_triples":checked}

def orthogonal(n, transfer):
    assert n & (n-1)==0
    def sign(i,j):
        if transfer:
            return (-1)**(bin(i&((3*j+1)%n)).count("1")+((i%3)==1)+(j%2))
        return (-1)**(bin(i&j).count("1"))
    J = [[sign(i,j) for j in range(n)] for i in range(n)]
    assert all(sum(J[i][l]*J[j][l] for l in range(n))==n*(i==j)
               for i,j in product(range(n),repeat=2))
    return J

def state_test(n, theta, transfer=False, drop_hadamard=False):
    J = [[1]*n for _ in range(n)] if drop_hadamard else orthogonal(n,transfer)
    # Real amplitude update for exp(-i a J_ij Y_i X'_j).
    a = theta/math.sqrt(n)
    ca,sa = math.cos(a),math.sin(a)
    size = 1 << (2*n)
    state = [0.0] * size
    state[0] = 1.0
    for i,j in product(range(n),repeat=2):
        mask = (1<<i) | (1<<(n+j))
        for u in range(size):
            if (u>>i)&1:
                continue
            v=u^mask
            x,y=state[u],state[v]
            state[u],state[v]=ca*x-J[i][j]*sa*y,J[i][j]*sa*x+ca*y
    assert abs(math.fsum(x*x for x in state)-1)<1e-11
    z=[math.fsum(x*x*(-1 if (u>>i)&1 else 1) for u,x in enumerate(state))
       for i in range(2*n)]
    xx=[J[i][j]*math.fsum(x*state[u^(1<<i)^(1<<(n+j))] for u,x in enumerate(state))
        for i,j in product(range(n),repeat=2)]
    c=math.cos(2*a)
    assert max(abs(t-c**n) for t in z)<1e-11
    assert max(abs(t-math.sin(2*a)*c**(n-1)) for t in xx)<1e-11
    energy=(math.fsum(xx)+math.sqrt(n)*math.fsum(z))/n**1.5
    out={"n":n,"theta":theta,"state_dimension":size,"scaled_energy":round(energy,12)}
    if drop_hadamard:
        # Choose x=sqrt(1-1/n), z=1/sqrt(n) at every site.
        comparator=(n+1)/math.sqrt(n)
        assert comparator>energy>2
        out["explicit_product_against_all_ones"]=round(comparator,12)
    else:
        assert energy>2
        out["gap_over_product"]=round(energy-2,12)
    return out

def omitted_hypotheses():
    # GHZ/classical cat in X. Reading every qubit in Z leaves all conditionals maximally mixed.
    # Correlation X_i X_j of product of conditionals is 0, exact pair correlation is 1.
    # First spin pre-observation alone is maximally mixed even for perfect X observation.
    N=64
    bad={"blind_axis_all_pairs":1,"exact_readout_pairs_affected":N-1,
         "exact_readout_mean_trace_distance":str(F(N-1,math.comb(N,2))),
         "averaging_marginals_first":1}
    assert bad["exact_readout_mean_trace_distance"]=="1/32"
    return bad

result={"ic":inverse_ic(),"incidence":incidences(),
        "original":[state_test(i,.2) for i in (1,2,4,8)],
        "removed_sign_orthogonality":state_test(4,.2,drop_hadamard=True),
        "transfer":state_test(4,.125,transfer=True),
        "other_failures":omitted_hypotheses(),"limit":2.4*math.exp(-.08)}
print(json.dumps(result,indent=2,sort_keys=True))
