"""M62 on more than two groups. Pricing a signed table needs multiple cut levels."""
from itertools import product
import json


def instance(n,b,r,h=0):
    if n<2 or min(r-b,b,h)<0:
        raise ValueError('bad chain')
    return dict(mode='margins',
                m=[[(r if i-j in (0,1) else b)+h*(i==j) for j in range(n)]
                   for i in range(n)],
                row=[r+h]+[h]*(n-1),col=[h]*(n-1)+[r+h])


def value(p,a,c):
    def loss(d):
        return max(0,d,-1-d)
    return (sum(x*y for x,y in zip(p['row'],a))-sum(x*y for x,y in zip(p['col'],c))
            -sum(m*loss(i-j) for i,row in zip(a,p['m']) for j,m in zip(c,row)))


def witness(n,b,r,h=0):
    p=instance(n,b,r,h)
    x=[0]+[r-(2*k*(n-k)-1)*b for k in range(1,n)]
    d=[[(b if i<j else -b if i>j+1 else -x[i] if i==j+1 else 0)
        for j in range(n)] for i in range(n)]
    for i,row in enumerate(d):
        row[i]=p['row'][i]-sum(row)
        assert row[i]>=0 and x[i]>=0 and all(abs(v)<=m for v,m in zip(row,p['m'][i]))
    assert list(map(sum,d))==p['row'] and list(map(sum,zip(*d)))==p['col']
    slope=list(reversed(range(n)))
    optimum=(n-1)*r-b*sum(k*k for k in range(n))
    assert value(p,slope,slope)==optimum==sum(max(0,-v) for row in d for v in row)
    # The best binary potential can be enumerated over row sets alone:
    # for each column either pay its demand or the incoming selected capacity.
    best=max(sum(a*b for a,b in zip(w,p['row']))-
             sum(min(c,sum(a*b for a,b in zip(w,col)))
                 for c,col in zip(p['col'],zip(*p['m']))) for w in product((0,1),repeat=n))
    assert best==max(0,r-b-(n-2)*min(h,b))
    return dict(n=n,b=b,r=r,h=h,cut=best,optimum=optimum,table=d)


if __name__=='__main__':
    cases=[witness(3,8,40,h) for h in (0,10**6)]
    cases.extend(witness(3,8,r,8) for r in (24,25))
    cases.extend(witness(n,8,8*n*n) for n in range(2,10))
    print(json.dumps(cases,separators=(',',':')))
