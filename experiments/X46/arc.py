"""Check the atom suggested by the independent interpolation argument.

Use actual local sends and a linear decoder on every standard input. A
separate finite-field implementation verifies each output. No test message
or helper has access to another helper's symbols.
"""
from itertools import combinations
from pathlib import Path
import sys
import json

HERE = Path(__file__).resolve().parent
sys.path.insert(0,str(HERE.parents[1]/'x/kg'))
import amplify


def mul(a,b,q):
    # GF(4), GF(8), GF(16), polynomial bit representation.
    modulus = {4:7,8:11,16:19}[q]
    out = 0
    while b:
        if b & 1:
            out ^= a
        a <<= 1
        if a & q:
            a ^= modulus
        b >>= 1
    return out


def verify(data, ans):
    q,h,w,r = data['q'],data['target'],len(data['target']),data['r']
    cols = data['columns']
    # Factor each nonzero row combination into a local message and a decoder.
    assert not ans['full']
    total = offset = 0
    for block in ans['construction']:
        send = []
        n = block['size']
        for j,a in block['terms']:
            row = next(v for v in a if any(v))
            p = next(i for i,x in enumerate(row) if x)
            decode = [next(x for x in range(q) if mul(x,row[p],q)==v[p]) for v in a]
            assert [[mul(c,x,q) for x in row] for c in decode]==a
            send.append((j,row,decode))
        for _ in range(block['repeat']):
            for u in range(w):
                for v in range(n):
                    out = [0]*n
                    for j,row,decode in send:
                        m = mul(row[v],cols[j][u],q)
                        for t,d in enumerate(decode):
                            out[t] ^= mul(d,m,q)
                    assert out == [h[u] if t==v else 0 for t in range(n)]
            total += len(send)
            offset += n
    assert offset==r and ans['exact']==total
    return total


def run():
    checks, examples, basis = [], {}, 0
    for q in (4,8,16):
        for n in sorted({5,6,7,8,q+1} & set(range(5,q+2))):
            # ECP Example 5.7 has n=6 and q>=8.
            conic = [[1,t,mul(t,t,q)] for t in range(q)]
            points = conic[:n-1]+[[0,0,1],[0,1,0]]
            for indices in combinations(range(n+1),3):
                assert amplify.Field(q).rank([points[i] for i in indices])==3
            by_rank = {}
            for r in (1,2,3,4,7,11):
                costs = []
                for i,h in enumerate(points):
                    data = dict(q=q,target=h,columns=points[:i]+points[i+1:],r=r)
                    ans = amplify.solve(data)
                    k = ((n-1)//2 if i==n else 2)
                    assert ans['order']==k and ans['exact']==2*r+(r+k-1)//k
                    costs.append(verify(data,ans))
                    basis += r*3
                    if q==8 and n==7 and r==3 and i in (0,n):
                        examples[str(i)] = dict(input=data,solution=ans)
                by_rank[str(r)] = costs
            # Same field and length, last column also on the conic.
            control = None
            if n <= q:
                ordinary = points[:-1] + [conic[n-1]]
                control = [amplify.solve(dict(q=q,target=h,r=3,
                           columns=ordinary[:i]+ordinary[i+1:]))['exact']
                           for i,h in enumerate(ordinary)]
                assert control == [9]*(n+1)
            checks.append(dict(q=q,N=n,cost=by_rank,plain_r3=control))
    return dict(families=checks,decoded_basis_inputs=basis,examples=examples)


if __name__ == '__main__':
    output = run()
    for name,d in [('arc',output),('example',output['examples']['7']['input'])]:
        path = HERE / (name+'.json')
        contents = json.dumps(d,separators=(',',':'))+'\n'
        if '--check' in sys.argv:
            assert path.read_text()==contents
        else:
            path.write_text(contents)
    print(len(output['families']),output['decoded_basis_inputs'])
    print([v['cost']['3'] for v in output['families'] if v['q']==8])
