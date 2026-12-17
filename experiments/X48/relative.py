from fractions import Fraction as Q
import json
from pathlib import Path
import subprocess
import sys
from bounds import Audit,K,below,above
from real import root,dec
from color import neutral


def compute(path,ns):
    inp=''.join(f'{n} {root(n,Q(1,10))} {root(n,Q(5,22))}\n' for n in ns)
    rows=subprocess.run([path],text=True,input=inp,capture_output=True,check=True)
    result=[list(map(int,r.split())) for r in rows.stdout.splitlines()]
    assert [r[0] for r in result]==ns
    return result


def summary(n,ordinary,T,sub,F):
    v=sum(sub);z=sum(ordinary)
    t=neutral(sub)/v
    b=neutral(ordinary)/z
    ratio=t/b
    ret=dict(ordinary=ordinary,treated=sub,base=dec(b),share=dec(t),relative=dec(ratio),
             fixed=bool(15*t>=4),passes=bool(40*t>=39*b))
    if T:
        assert len(T)==len(F)==257
        ret.update(maxima=[T.index(max(T)),F.index(max(F))],accepted=sum(40*f*z>=39*t*v for t,f in zip(T,F)),
                   relative_range=[dec(g(Q(f*z,t*v) for t,f in zip(T,F))) for g in (min,max)])
    return ret


def check_const(a):
    u=Q(22,5);m=a.mass(u)[0];l,h=a.g.sieve(10)
    r,s=a.g.mass(u)
    A,B,C=a.shape(u)
    b,d=[neutral([0,A[i],B[i],C[i]]) for i in range(2)]
    cost=K*(B[1]/4+C[1]/8)
    eta=Q(39,40)
    # On the prime-free slice, theta = eta * ordinary neutral fraction.
    # With Z the ordinary rough mass, B neutral:
    # P/2 >= m/2 - cost + (eta*a - b_v)*B - eta*m*B/Z.
    gap=m/2-cost+(eta*l-h)*d-eta*m*d/r
    # Same proof with the independent lower endpoint for theta.
    gap_weak=m/2-cost-h*d+eta*b/s*(l*r-m)
    assert gap>=gap_weak>0
    return dict(relative=str(eta),G_lower=below(2*gap),
                theta_lower=below(eta*b/s),G_lower_separate=below(2*gap_weak),
                relative_if_sparse_upper=above((h*d+cost-m/2)*s/(b*(l*r-m))))


def run(bin1,bin2,out):
    old={}
    for line in (out/'colors.jsonl').read_text().splitlines():
        n,p,i,c,r,w=json.loads(line)
        if p==257:old[n,i]=c+w
    known=list(dict.fromkeys(n for n,i in old))
    new=[2**24+2*(227*i+123) for i in range(8)]+[2**k//30030*30030 for k in (23,24)]
    large=[2**k+2*(k+3) for k in range(27,33)]
    cases=compute(bin1,known+new)
    results=[]
    prev={}
    for n,*arr in cases:
        assert len(arr)==3*261
        for i in (0,1):
            j=261*(i+1)
            item=arr[j:j+261]
            if n in known:assert old[n,i]==item
            a=summary(n,arr[:4],arr[4:261],item[:4],item[4:])
            results.append(dict(N=n,rotation=i,batch='old' if n in known else 'holdout',**a))
            if i==0:prev[n]=arr[:4]+item[:4]
    for n,*arr in compute(bin2,[known[0],known[2],new[0]]+large):
        if n in prev:
            assert prev[n]==arr
        else:
            results.append(dict(N=n,rotation=0,batch='large',**summary(n,arr[:4],[],arr[4:],[])))
    (out/'relative.json').write_text(json.dumps(dict(certificate=check_const(Audit()),rows=results),
                                                indent=2)+'\n')
    (out/'relative.jsonl').write_text(''.join(json.dumps(r,separators=(',',':'))+'\n' for r in cases))


if __name__=='__main__':
    run(*sys.argv[1:3],Path(sys.argv[3]))
