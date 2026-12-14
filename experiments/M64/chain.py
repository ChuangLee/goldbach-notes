"""Sum five restricted counts first. Left-side mask selection and the diagonal price are audited."""
import json
from pathlib import Path
from math import isqrt
from collections import Counter

HERE = Path(__file__).resolve().parent


def flags(n):
    ps = bytearray(b'\1')*(n+1)
    ps[:2] = b'\0\0'
    for i in range(2,isqrt(n)+1):
        if ps[i]:
            ps[i*i::i] = bytes((n-i*i)//i+1)
    return ps


def run(n,ps,menu,weight):
    def prime(x):
        return ps[x] if x>1 else 0
    totals = [0]*5
    switched = 0
    # Compile on left bits before multiplying by any right bit. Keep coefficient per address.
    ledger = Counter()
    for t in range(0,n-5,2):
        j = 0 if prime(3+t) else 5
        for k in range(5):
            h = menu['h'][j+k]
            if h==t:
                h = menu['backup'][k]
                switched += 1
            assert h!=t
            for u in menu['order']:
                if prime(u+h):
                    # (u+h)+(n-t-u)=n+(h-t). The second factor may be out of range.
                    totals[k] += prime(n-t-u)
                    ledger[t+u] += weight[k]
    direct = sum(prime(x)*prime(n-x) for x in range(3,n-2,2))
    d = sum(w*v for w,v in zip(weight,totals))
    assert d==3*direct-prime(n-33) and (d+1)//3==direct
    # A universal identity, even with arbitrary replacement of every right primality bit.
    for x in range(3,n+260,2):
        target = 3*prime(x) if x<=n-3 else 0
        assert ledger[x]==target+int(x==n+29)-int(x==33)
    return dict(N=n,S=totals,raw=d,ordered=direct,boundary=prime(n-33),backup=switched)


def main():
    menu = json.loads((HERE/'shifts.json').read_text())['chain']
    w = [1,-2,-1,1,1]
    ps = flags(132000)
    for k in (0,1):
        cols = [sum(w[j]*ps[x+menu['h'][5*k+j]] for j in range(5)) for x in menu['order']]
        assert cols==[1,-1,0,0,0,0,0,0,3*(1-k)]
    samples = list(range(6,258,2))+[500,1000,12346,18000,32768,65536,131072]
    data = [run(n,ps,menu,w) for n in samples]
    return dict(weight=w,checked=len(data),residuals=sorted({d['boundary'] for d in data}),
                samples=data[:3]+data[-7:])


if __name__=='__main__':
    print(json.dumps(main(),separators=(',',':')))
