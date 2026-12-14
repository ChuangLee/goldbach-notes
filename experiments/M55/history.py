"""Read the public S(p) table locally. Save derived measurements, not the table."""
from pathlib import Path
import gzip
import json
import hashlib
import re
import sys
from pairs import BASE
from verify import negative

URL = 'https://sweet.ua.pt/tos/goldbach/t0.txt.gz'
SHA = 'fa5e73f253154342e2d13ad095f32bab4a1670c517baaf9b3da42751f8010fce'


def prime(n):
    if negative(n):
        return False
    if n<=2000:
        return True
    assert n<=4*10**18
    d=n-1
    while d%2==0:
        d//=2
    for a in (2,3,5,7,11,13,17,19,23,29,31,37):
        c=pow(a,d,n)
        if c==1:
            continue
        i=d
        while c!=n-1:
            i*=2
            if i>=n-1:
                return False
            c=c*c%n
    return True


def joint(n,e):
    # T at S(e). For n>4 both summands are odd, hence every distance is odd.
    if n==4:
        return 2
    for t in range(1,3*e,2):
        for j in (n-t,n+t):
            p,r=divmod(j,3)
            if not r and prime(p) and prime(n-p):
                return t
    return 3*e


def history(path):
    raw=Path(path).read_bytes()
    assert hashlib.sha256(raw).hexdigest()==SHA
    data=[]
    for line in gzip.decompress(raw).decode('latin-1').splitlines():
        m=re.match(r'^\s*\d+\s+(\d+)(\*?)\s+(\d+)\*?\s+(\d+)\s',line)
        if m:
            p,record,N,count=m.groups()
            p,N,count=map(int,(p,N,count))
            assert prime(p) and prime(N-p)
            data.append((joint(N,p),p,N,count,bool(record)))
    assert len({p for t,p,n,c,r in data})==len(data)==1101
    assert sum(c for t,p,n,c,r in data)==2*10**18-1
    ranks=sorted(data,reverse=True)
    records=[t for t,p,n,c,r in data if r]
    return dict(url=URL,sha256=SHA,known=len(data),p_records=len(records),max_record_T=max(records),
                first_T_desc=[[t,p,str(n)] for t,p,n,c,r in ranks if t>=max(records)],
                counts_T_at_least={str(k):sum(t>=k for t,p,n,c,r in data)
                                   for k in (3027,7979,7980,9057,11195,11653,11654)},
                T_in_increasing_known_p=[t for t,p,n,c,r in sorted(data,key=lambda d:d[1])])


if __name__=='__main__':
    d=history(sys.argv[1])
    print(d['first_T_desc'],d['counts_T_at_least'])
    out=json.dumps(d,separators=(',',':'))+'\n'
    if '--check' in sys.argv:
        assert out==(BASE/'history.json').read_text()
    else:
        (BASE/'history.json').write_text(out)
