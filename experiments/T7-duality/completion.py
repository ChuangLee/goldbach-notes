"""Find a full target-zero PSD matrix by completing sparse principal blocks and checking all boxes."""
import csv
import time
import numpy as np
from scipy import sparse
import cvxpy as cp
from run import OUT,truth_check
from hierarchy import Library


def clique_sets(lib,p,extra=(),with_order=False):
    adj=[set() for _ in lib.nodes]
    for a,b in [*p.pairs,*extra]:
        if a!=b:
            adj[a].add(b);adj[b].add(a)
    todo=set(range(len(adj)))
    candidates=[]
    order=[]
    while todo:
        v=min(todo,key=lambda i:(len(adj[i]),i))
        ns=adj[v]
        candidates.append(ns|{v})
        order.append((v,np.array(sorted(ns),dtype=int)))
        for a in ns:
            adj[a].remove(v)
            adj[a].update(ns-{a})
        todo.remove(v)
    cliques=[]
    for group in sorted(candidates,key=len,reverse=True):
        if not any(group<=s for s in cliques):
            cliques.append(group)
    result=[np.array(sorted(s)) for s in cliques]
    return (result,order) if with_order else result



def complete(lib,p,extra):
    cliques,order=clique_sets(lib,p,extra,with_order=True)
    keys=sorted({(a,b) for s in cliques for a in s for b in s if a<=b})
    where={ij:j for j,ij in enumerate(keys)}
    used=np.array([where[tuple(ij)] for ij in p.pairs])
    n=len(lib.nodes);a,b=np.array(keys).T
    x=cp.Variable(n);y=cp.Variable(len(keys))
    target=np.array([where[ij] for ij in lib.edges])
    other=np.ones(len(keys),dtype=bool);other[target]=False
    eps=5e-5
    cons=[x>=eps,x<=1-eps,y[target]==0.,y[other]>=eps,
          y<=x[a]-eps,y<=x[b]-eps,y>=x[a]+x[b]-1+eps]
    for s in cliques:
        ids=[where[min(i,j),max(i,j)] for i in s for j in s]
        col=cp.reshape(x[s],(len(s),1),order="C")
        Y=cp.reshape(y[ids],(len(s),len(s)),order="C")
        cons.append(cp.bmat([[np.ones((1,1)),col.T],[col,Y]]) >> 0)
    diag=sparse.diags(1/p.scales)
    val=(diag@p.A)@x+(diag@p.B)@y[used]
    lo=p.lo/p.scales;hi=p.hi/p.scales
    for ids,rhs,sgn in ((np.flatnonzero(lo==hi),hi,0),
                        (np.flatnonzero(np.isfinite(lo)&(lo!=hi)),lo,-1),
                        (np.flatnonzero(np.isfinite(hi)&(lo!=hi)),hi,1)):
        if len(ids):
            cons.append(val[ids]==rhs[ids] if sgn==0 else sgn*val[ids]<=sgn*rhs[ids])
    # A feasibility solve on the target-zero face avoids estimating a tiny minimum by subtraction.
    prob=cp.Problem(cp.Minimize(0.),cons)
    prob.solve(solver="CLARABEL",max_iter=120,tol_gap_abs=1e-9,tol_feas=1e-9,max_threads=1)
    if x.value is None:
        return None,None,[],prob.status,len(cliques),max(map(len,cliques))+1
    w=x.value
    K=np.zeros((n,n))
    # Conditional-covariance completion in reverse perfect elimination order.
    previous=[]
    for v,s in reversed(order):
        if len(s):
            cov=y.value[[where[min(v,j),max(v,j)] for j in s]]-w[v]*w[s]
            alpha=np.linalg.lstsq(K[np.ix_(s,s)],cov,rcond=1e-11)[0]
            vals=alpha@K[np.ix_(s,previous)]
            K[v,previous]=K[previous,v]=vals
            K[v,s]=K[s,v]=cov
        K[v,v]=y.value[where[v,v]]-w[v]**2
        previous.append(v)
    Y=K+np.outer(w,w)
    bad=np.maximum.reduce((-Y,Y-w[:,None],Y-w[None,:],w[:,None]+w[None,:]-1-Y))
    tr=np.triu_indices(n)
    orderbad=np.argsort(bad[tr])[::-1]
    add=[]
    for z in orderbad:
        i,j=tr[0][z],tr[1][z]
        if bad[i,j]<=2e-8:
            break
        if (i,j) not in where:
            add.append((i,j))
    return w,Y,add,prob.status,len(cliques),max(map(len,cliques))+1


if __name__=="__main__":
    lib=Library(2310,12);truth_check(lib);p=lib.pack(8)
    extra=set()
    with (OUT/"completion-2310.csv").open("w") as out:
        wr=csv.writer(out)
        wr.writerow(("round","extra_edges","cliques","max_dim","status","failed_missing_boxes",
                     "max_box_violation","scaled_row_error","min_eigen","target","seconds"))
        for it in range(6):
            start=time.monotonic()
            x,Y,add,status,cl,dim=complete(lib,p,extra)
            if x is None:
                wr.writerow((it,len(extra),cl,dim,status,"","","","","",time.monotonic()-start));break
            a,b=p.pairs.T
            val=p.cost[len(x):]@Y[a,b]
            err=np.max(p.violation(p.values(x,Y[a,b]))/p.scales)
            Z=np.block([[np.ones((1,1)),x[None,:]],[x[:,None],Y]])
            eig=np.linalg.eigvalsh(Z)[0]
            box=max(0.,-Y.min(),(Y-x[:,None]).max(),(x[:,None]+x[None,:]-1-Y).max())
            wr.writerow((it,len(extra),cl,dim,status,len(add),box,err,eig,val,time.monotonic()-start))
            out.flush();print(it,len(add),box,err,eig,val,flush=True)
            if not add:
                if max(box,err,-eig)<1e-7:
                    np.savez_compressed(OUT/"completed-2310-C8.npz",n=lib.nodes,cap=lib.u,x=x,Y=Y)
                break
            extra.update(add[:120])
