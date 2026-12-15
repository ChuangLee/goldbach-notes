"""Independent audit of the numerical witness using primality and row-wise remainders."""
import json
from math import isqrt
from pathlib import Path
from sys import argv


def audit(filename):
    w=json.loads(Path(filename).read_text())
    X=w['X']
    N=w['N']
    U=isqrt(X)
    prime=bytearray([1])*(X+1)
    prime[:2]=b'\0\0'
    for d in range(2,U+1):
        if prime[d]:
            prime[d*d::d]=bytes((X-d*d)//d+1)
    def rough_pair(p):
        for a in range(2,isqrt(p)+1):
            if p%a==0:
                return a**12>X and a!=p//a and prime[a] and prime[p//a]
        return False
    full={N-p for p in range(X//2+1,X+1) if prime[p] and X<2*(N-p)<=2*X}
    assert sorted(full)==w['original_prime_rows_x']
    for label in ('real','P2'):
        doc=w[label]
        removed=set(doc['removed_x'])
        inserted=set(doc['inserted_x'])
        assert len(removed)==len(doc['removed_x'])==len(inserted)==len(doc['inserted_x'])
        assert removed<=full and removed.isdisjoint(inserted)
        assert all(X<2*x<=2*X and X<2*(N-x)<=2*X and not prime[x] for x in inserted)
        assert doc['source_is_full']==(label=='P2')
        if label=='real':
            assert inserted<=full
            source=removed
        else:
            assert inserted.isdisjoint(full)
            assert all(rough_pair(N-x) for x in inserted)
            source=full
        dest=(source-removed)|inserted
        assert len(source)==len(dest) and doc['first_d']==1
        for rows,field in ((source,'before'),(dest,'after')):
            # Recompute the AP totals from the first endpoints, one modulus at a time.
            first=[N-x for x in rows]
            actual=[sum(p%d==N%d for p in first) for d in range(1,U+1)]
            assert actual==doc['A_d']
            assert sum(prime[x] for x in rows)==doc[field]
        assert doc['before']>doc['after']==0
        print(label, len(source), len(inserted), doc['before'], doc['after'], U)


if __name__=='__main__':
    audit(argv[1] if len(argv)>1 else Path(__file__).with_name('swaps-witness.json'))
