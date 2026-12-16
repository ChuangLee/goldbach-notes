"""Exact universal S-unit lift and collision witness. No external inputs."""
import json
from math import gcd, isqrt, prod


def multiply(left, right):
    out = [0] * (len(left)+len(right)-1)
    for i, x in enumerate(left):
        for j, y in enumerate(right):
            out[i+j] += x*y
    return out


def value(poly, x, modulus):
    result = 0
    for coefficient in reversed(poly):
        result = (result*x + coefficient) % modulus
    return result


def lift(N, ell, anchor, residues):
    assert all(gcd(v, N)==1 for v in [ell, anchor, *residues])
    assert ell>=2 and all(ell%p for p in range(2,isqrt(ell)+1))
    final = -pow(ell*prod(residues),-1,N) % N
    images = [*residues,final]
    quadratics = []
    poly = [1]
    for i, v in enumerate(images):
        c = (v % N) + (i+1)*N
        Q = [anchor*anchor+c, -2*anchor, 1]
        assert Q not in quadratics and Q[1]*Q[1]<4*Q[0]
        assert value(Q,anchor,N)==v%N
        quadratics.append(Q)
        poly=multiply(poly,Q)
    k=len(images)
    f=[ell*x for x in poly]
    f[0]+=1
    assert f[-1]==ell and f[0]%ell==1
    assert all(x%ell==0 for x in f[1:])
    assert value(f,anchor,N)==0
    certificates=[]
    for (C,A,_) in quadratics:
        # Same linear terms. The half-resultants are |Q_j(z_i)|=|C_j-C_i|.
        R=prod(abs(D-C) for D,B,_ in quadratics if D!=C)
        assert ell*R>12*k
        certificates.append(R)
    return {"N":N,"ell":ell,"m":anchor,"images":images,"k":k,
            "degree":len(f)-1,"max_coeff_bits":max(abs(x).bit_length() for x in f),
            "smallest_R":min(certificates),"f_mod_N_at_m":value(f,anchor,N),
            "all_images_product":prod(images)%N,
            "tautology":(ell*prod(images)+1)%N}


def probe():
    tests=[lift(55,2,7,[1,1,1,1]),lift(12209,223,112,[2,3,5,7,11,13]),
           lift(77,3,2,[1]*32)]
    # Removing distinctness yields literal duplicate units.
    Q=[3,1,1]
    repeated=[2*x for x in multiply(Q,Q)]
    repeated[0]+=1
    assert repeated==[19,12,14,4,2]
    return {"lifts":tests,"duplicate_quadratic":Q,"repeated_f":repeated}


if __name__=="__main__":
    print(json.dumps(probe(),indent=2))
