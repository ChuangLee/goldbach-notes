"""X119. Exact integer matrix checks for the four-qubit alternating test.
Use 16Q formed with the unscaled Pauli matrices. Entries are Gaussian
integers stored as complex pairs. The absolute intermediate bounds are
below 2**40, hence no floating point rounding in the identities.
"""
from itertools import permutations, product
import json

I = [[1, 0], [0, 1]]
X = [[0, 1], [1, 0]]
Y = [[0, -1j], [1j, 0]]
Z = [[1, 0], [0, -1]]
A = [I, X, Y, Z]
diagonal = [[1, 0], [0, 2]]
rho = [[2, 0], [0, -1]]
rho_abs = [[2, 0], [0, 1]]

def tens(a, b):
    return [[u*v for u in ar for v in br] for ar in a for br in b]

def mul(a, b):
    bt = list(zip(*b))
    return [[sum(x*y for x, y in zip(ar, col)) for col in bt] for ar in a]

def sm(*terms):
    return [[sum(f*m[i][j] for f, m in terms) for j in range(len(terms[0][1]))]
            for i in range(len(terms[0][1]))]

def tr(a):
    return sum(row[i] for i, row in enumerate(a))

def close(a):
    return all(x == 0 for row in a for x in row)

def parity(p):
    return (-1)**sum(u > v for i, u in enumerate(p) for v in p[i+1:])

def verify():
    q = []
    for i in range(4):
        q.append(sm(*[(parity([i,a,b,c]), tens(A[a], tens(A[b], A[c])))
                      for a,b,c in permutations(sorted(set(range(4))-{i}))]))
    Q = sm(*[(1,tens(a,w)) for a,w in zip(A,q)])
    S = mul(Q,Q)
    c = 192
    assert mul(Q,S) == sm((c,Q))
    assert tr(S) == 2*c
    for i,j in product(range(4), repeat=2):
        block = mul(S, mul(tens(A[j],q[i]), S))
        assert sm((4,block)) == sm((int(i == j)*c*c,Q))

    # Move the extra B tensor factor to the right.
    bterms = [(Z,diagonal), (X,X), (Y,Y)]
    R = sm(*[(1,tens(tens(a,q[3]),d)) for a,d in bterms])
    P0 = tens(S,I)
    assert sm((4,mul(P0,mul(R,P0)))) == sm((c*c,tens(Q,diagonal)))
    # The compressed approximation is H times 2D/3.
    assert sm((3,I),(-2,diagonal)) == Z
    assert tr(rho)==1 and tr(rho_abs)==3
    for _,d in bterms:
        assert tr(mul(rho,d))==0
    basis=[]
    for a,b in product(range(4), repeat=2):
        basis.append((2,[(A[a],A[b])]))
    basis.extend([(0,[(I,I)]), (1,bterms)])
    cnt=0
    for k,terms in basis:
        for idx in product(range(4),repeat=3):
            if k+2*sum(i!=0 for i in idx)>5:
                continue
            old=tens(A[idx[0]],tens(A[idx[1]],A[idx[2]]))
            assert sum(tr(mul(Q,tens(a,old))) * tr(mul(rho,d)) for a,d in terms)==0
            cnt+=1
    print(json.dumps({"N":4,"T":6,"unscaled_Q_cubic_factor":c,"support_rank":2,
                      "cofactor_checks":16,"low_cost_products":cnt,
                      "compressed_error":"1/3"},sort_keys=True))

if __name__=='__main__':
    verify()
