"""Cross-check the five-site mask, signed extension and M61 corners."""
from itertools import product
import json
import numpy as np
from scan import HERE, Q, F, RED, select, words, spec, weigh


def signed(hist):
    # Input indexed by V and W. Word digits are V_i + 2 W_i.
    phi = np.array([[1,1,0,0],[1,0,1,0],[-1,0,0,1]],dtype='int64')
    z = np.array([[1]])
    for _ in range(5):
        z = np.kron(z,phi)
    u = np.arange(1024)
    code = np.zeros_like(u)
    for j in range(4,-1,-1):
        code = code*4+(u>>(j+5))%2+2*((u>>j)%2)
    return hist.reshape(-1,1024)@z[:,code].T


def corners():
    rows = json.loads((HERE.parent/'M61/cube.json').read_text())['data']
    out = []
    for r in rows:
        counts = np.zeros((2,5),dtype=int)
        for t in r['rows']:
            s = list(map(int,t['take']['word'][:5]))
            a,b = [sum((16>>i)*((x>>k)&1) for i,x in enumerate(s)) for k in (0,1)]
            on = a in (16,17)
            counts[t['bits'].count('1')%2] += [s.count(0),Q[a,b],on,on*Q[a,b],RED['1000*'][a,b]]
        out.append(dict(N=r['N'],panels=counts.tolist()))
    return out


def run():
    rows = json.loads((HERE/'scan.json').read_text())
    hist = np.array([r['hist'] for r in rows])
    z = signed(hist)
    assert np.array_equal(z.sum(axis=1),hist.sum(axis=(1,2)))
    letters = np.array(list(product((1,2,3),repeat=5)))
    v,w = (letters%2)@[16,8,4,2,1],(letters//2)@[16,8,4,2,1]
    normal = (z*Q[v,w])@np.eye(32,dtype=int)[v]
    a,b = np.indices((32,32))
    mask = select(a,'1000*')
    p1,p2,p3 = [((a|b)&i)==0 for i in [8,4,2]]
    base = mask*(4*(b&1)-6)
    paid = [mask*p1,mask*(4+8*(b&1))*p2,mask*p3]
    assert np.array_equal(RED['1000*'],base)
    assert np.array_equal(mask*Q,base+sum(paid))
    assert np.all(mask*Q<=12*mask*p2)
    assert np.array_equal(mask*(Q-F),8*mask*p2*(b&1))
    # Right flags iid with common composite probability b.
    bernstein = [int(Q[16,[j for j in range(32) if bin(j).count('1')==k]].sum())
                 for k in range(6)]
    assert np.array_equal(Q[16],Q[17])
    data = []
    for r,h,zr,nr in zip(rows,hist,z,normal):
        assert nr[16]+nr[17]==r['masks']['1000*']['normal']
        t = r['masks']['1000*']['Q']
        opt = weigh.solve(dict(spec,totals=dict(zip(words,r['totals']))))
        assert opt['maximum']==r['frontier'][0]['maximum']
        data.append(dict(N=r['N'],Zmin=int(zr.min()),negative=int(np.maximum(-zr,0).sum()),
                         normal_opt=int(np.maximum(nr,0).sum()),raw_opt=opt['maximum'],
                         paid=[int((h*f).sum()) for f in paid],forced=max(0,-(-t//12)),
                         centers=int((h*mask*p2).sum())))
    return dict(right_coefficients=bernstein,data=data,
                columns=['PP','Q','mask_count','mask_Q','normal'],cube=corners())


if __name__=='__main__':
    print(json.dumps(run(),separators=(',',':')))
