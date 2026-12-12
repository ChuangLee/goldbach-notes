"""Resolve the exact first empty odd d for each of three prefixes."""
import json
from sparse5 import Sparse,sys,math,np,stack,group,budget_cap,sp,linprog


def scan(q,eps,tag):
    cnt=q.s.fam('CNT3',q.w)
    if tag=='free':
        cnt=[]
    if tag=='10%':
        row,b,t=cnt[0]
        cnt=[(row,b,.1*t*t)]
    def probe(k):
        rows=q.I5+q.twists[:k]+cnt
        A=stack(rows)
        r=np.array([z[2] for z in rows])
        E=len(q.I5)
        r[:E]=q.G1
        b=A.sum(axis=1).A1+np.array([z[1] for z in rows])
        a,c,_=group(A)
        try:
            v,y,_=budget_cap(a,b,r,c,E,0,eps*q.npc,tol=1e-9,limit=135)
            if y is None:
                return False
            err=abs(a@y-b)
            if max(err-r)<.001 and err[:E].sum()<=eps*q.npc+.001:
                return True
        except (RuntimeError,np.linalg.LinAlgError):
            pass
        # Fallback with no objective or mass cap.
        k=a.shape[1]
        Z=sp.csr_matrix
        eye=sp.eye(E)
        M=sp.bmat([[a[:E],-eye],[-a[:E],-eye],[Z((1,k)),np.ones((1,E))],
                   [a[E:],Z((len(r)-E,E))],[-a[E:],Z((len(r)-E,E))]],format='csc')
        rhs=np.r_[b[:E],-b[:E],eps*q.npc,b[E:]+r[E:],r[E:]-b[E:]]
        upper=np.r_[np.full(k,np.inf),r[:E]]
        s=linprog(np.zeros(k+E),A_ub=M,b_ub=rhs,bounds=np.column_stack([np.zeros(k+E),upper]),
                  method='highs-ipm',options=dict(time_limit=110))
        if s.status not in (0,2):
            raise RuntimeError(s.message)
        return s.status==0
    lo,hi=0,len(q.I5)
    # Full T is already empty in the R5 scan without the count.
    while hi-lo>1:
        k=(lo+hi)//2
        live=probe(k)
        print(tag,k,live,file=sys.stderr,flush=True)
        if live:
            lo=k
        else:
            hi=k
    d=2*hi-1
    return dict(N=q.N,eps=eps,tag=tag,d=d,theta=round(math.log(d)/math.log(q.N),7))


if __name__=='__main__':
    q=Sparse(int(sys.argv[1]))
    t=1/math.log(q.N)
    for k in sys.argv[2]:
        eps=dict(a=.1,b=.03,c=t,d=t*t)[k]
        for tag in ('free','sqrt','10%'):
            print(json.dumps(scan(q,eps,tag)),flush=True)
