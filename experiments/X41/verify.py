"""Independent checker. No NumPy, no source prime mask inside the tested band."""
import json
from math import isqrt
from pathlib import Path


def primes(low,high):
    return [p for p in range(max(2,low),high+1)
            if all(p%q for q in range(2,isqrt(p)+1))]


def check(row):
    B=row['B']
    z,U=row['z'],row['U']
    assert z**3<=3*B//4<(z+1)**3 and U==(3*B//4-1)//(z+1) and U<B//8
    small = primes(2,U)
    inner = [q for q in small if q>z]
    assert row['K']==len(inner)
    mods = primes(B+1,2*B)[:len(inner)+32]
    selected = [int(v,16) for v in row['vectors_hex'][:7]]
    assert all(0<v<1<<len(mods) for v in selected)
    toggles = [sum(((v>>j)&1)<<i for i,v in enumerate(selected)) for j in range(len(mods))]
    top=3*B//4
    # Each modulus flips seven bits at once at its non-residues.
    values=bytearray(top)
    for ell,mask in zip(mods,toggles):
        if not mask:
            continue
        # Invert the toggles on the quadratic residues.
        table=bytes(i^mask for i in range(256))
        values=values.translate(table)
        for i in range(1,(ell+1)//2):
            x=i*i%ell
            if x<top:
                values[x]^=mask
    assert len({values[p] for p in inner})==1
    values[:B//8+1]=bytes(B//8+1)
    for q in small:
        if q>z:
            break
        values[::q]=bytes(len(values[::q]))
    values.extend(bytes(B+1-top))
    # Integer polynomial multiplication. A base digit exceeds all coefficients.
    width=(B.bit_length()+7)//8
    polys=[]
    for j in (range(7) if B<=8192 else []):
        a=bytearray((B+1)*width)
        a[::width]=values.translate(bytes((v>>j)&1 for v in range(256)))
        polys.append(int.from_bytes(a,'little'))
    # Explicit products only up to B=8192. For the other bands use a row of
    # bits per translate, and check only targets not already certified.
    hard=list(range(B//2+2,B+1,2))
    left=[int(''.join(str((x>>j)&1) for x in reversed(values)),2) for j in range(7)]
    right=[int(''.join(str((x>>j)&1) for x in values),2) for j in range(7)]
    misses = {}
    for j in range(1,7):
        for i in range(j):
            if B<=8192:
                prod=(polys[i]*polys[j]).to_bytes((2*B+2)*width,'little')
                hard=[n for n in hard if prod[n*width]%2==0]
            else:
                hard=[n for n in hard if (left[i]&(right[j]>>(B-n))).bit_count()%2==0]
        assert len(hard)==row['two_sided']['zero_by_width'][str(j+1)]
        if j>=5:
            misses[j+1]=hard
    assert not hard
    # Which of the new off-diagonal entries breaks the cancellation?
    first_break=[]
    for n in misses[6]:
        counts=[[(l & (r>>(B-n))).bit_count() for r in right] for l in left]
        basis={}
        for rowbits in counts:
            v=sum((s%2)<<i for i,s in enumerate(rowbits))
            while v:
                j=v.bit_length()
                if j not in basis:
                    basis[j]=v
                    break
                v^=basis[j]
        old=[counts[i][j] for j in range(6) for i in range(j)]
        assert not any(s%2 for s in old) and any(s%2 for s in counts[6][:6])
        first_break.append(dict(N=n,old_min=min(old),old_max=max(old),
                                with_seventh=counts[6][:6],mid=values[n//2],rank=len(basis)))
    return dict(B=B,passed=B//4,misses=misses,first_break=first_break)


if __name__=='__main__':
    assert __debug__
    data=json.loads((Path(__file__).parent/'characters.json').read_text())
    assert [r['B'] for r in data]==[2**k for k in range(12,19)]
    print(json.dumps([check(r) for r in data],indent=1))
