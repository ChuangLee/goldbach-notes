"""Generate violated C2 rows on demand, warm-starting a genuine independent-support weight."""
import csv
import math
import numpy as np
from hierarchy import Library, characters, check_budgets, INF
from run import OUT,truth_check
from solve import projected_witness
from growing_q import max_ratio


def violations(lib,Q,x,widths,seen):
    X=lib.X;nodes=lib.nodes
    cuts=[]
    for q in range(13,Q+1):
        a=np.bincount(nodes%q,weights=x*lib.u,minlength=q)
        units=np.gcd(np.arange(q),q)==1
        ap,ch=widths[q]; center=X/np.count_nonzero(units)
        lo=np.where(units,center-ap,-INF);hi=np.where(units,center+ap,X.bit_length())
        for s in np.flatnonzero((a<lo-2e-7)|(a>hi+2e-7)):
            name=f"AP.{q}.{s}"
            if name not in seen:
                cuts.append((name,(q,int(s)),None,lo[s],hi[s]))
        table=characters(q)
        sums=table@a; principal=X*np.all(np.isclose(table[:,units],1.),axis=1)
        for tag,g,c in (("re",sums.real,principal),("im",sums.imag,np.zeros(len(sums)))):
            for j in np.flatnonzero(abs(g-c)>ch+2e-7):
                name=f"chi.{q}.{j}.{tag}"
                if name not in seen:
                    chi=table[j].real if tag=="re" else table[j].imag
                    cuts.append((name,(q,int(j)),chi,c[j]-ch,c[j]+ch))
    return cuts


def affine_repair(lib,p,x,seed):
    """Only free coordinates with no mutual quadratic monomial. The repair LP is then exact."""
    from scipy import sparse
    from scipy.optimize import linprog
    from solve import split_rows
    from hierarchy import arithmetic
    n=len(x);a,b=p.pairs.T
    rng=np.random.default_rng(seed)
    blocked=np.zeros(n,dtype=bool);blocked[a[a==b]]=True
    adj=[[] for _ in range(n)]
    for i,j in p.pairs:
        if i!=j:
            adj[i].append(j);adj[j].append(i)
    order=rng.permutation(np.flatnonzero(x>1e-12))
    base=arithmetic(lib.X)[1][lib.nodes]
    # Pure powers at small bases can absorb nonunit-AP violations individually.
    order=np.r_[order[base[order]!=lib.nodes[order]],order[base[order]==lib.nodes[order]]]
    ids=[]
    for i in order:
        if not blocked[i]:
            ids.append(i)
            blocked[adj[i]]=True
            if lib.N<500000 and len(ids)>=4096:
                break
    ids=np.asarray(ids,dtype=int)
    bi=np.arange(len(a))
    G=sparse.csr_matrix((np.r_[x[b],x[a]],(np.r_[bi,bi],np.r_[a,b])),shape=(len(a),n))
    J=(sparse.diags(1/p.scales)@(p.A+p.B@G))[:,ids].tocsr()
    groups=None
    if lib.N>=500000:
        nodes=lib.nodes[ids]
        signatures=[]
        for r in p.rows:
            fields=r.name.split(".")
            if fields[0] in ("AP","chi") and int(fields[1])>12:
                signatures.append(r.lin[ids]>0)
        tags=np.packbits(np.column_stack(signatures),axis=1)
        _,sig=np.unique(tags,axis=0,return_inverse=True)
        bins=np.minimum(7,8*nodes//lib.N)
        labels=sig*128 + (nodes%15)*8 + bins
        powers=base[ids]!=nodes
        labels[powers]=labels.max()+1+np.arange(np.count_nonzero(powers))
        _,label=np.unique(labels,return_inverse=True)
        g=int(label.max())+1
        ii=np.arange(len(ids))
        groups=sparse.csr_matrix((np.r_[1-x[ids],-x[ids]],(np.r_[ii,ii],np.r_[label,g+label])),
                                 shape=(len(ids),2*g))
        J=(J@groups).tocsr()
    v=p.values(x)
    pad=np.where(p.lo==p.hi,0,2e-8)
    F,d,H,e,_,_=split_rows(J,(p.lo-v)/p.scales+pad,(p.hi-v)/p.scales-pad,
                            [r.name for r in p.rows])
    k=J.shape[1]
    if groups is not None and lib.kind=="twins":
        # A fixed movement radius keeps the large twin LP in its short row space.
        cost=np.asarray(abs(groups).sum(axis=0)).ravel()
        for radius in (.25,.5,1.):
            res=linprog(cost,A_ub=F,b_ub=d,A_eq=H,b_eq=e,bounds=(0,radius),method="highs-ipm",
                        options={"time_limit":40.,"primal_feasibility_tolerance":1e-9,
                                 "dual_feasibility_tolerance":1e-9})
            if res.success:
                y=x.copy()
                y[ids]+=groups@res.x
                return np.clip(y,0,1)
        return None
    eye=sparse.eye(k,format="csr");ones=sparse.csr_matrix(-np.ones((k,1)))
    C=sparse.vstack((sparse.hstack((F,sparse.csr_matrix((len(d),1)))),
                     sparse.hstack((eye,ones)),sparse.hstack((-eye,ones))),format="csr")
    H=sparse.hstack((H,sparse.csr_matrix((len(e),1))),format="csr")
    bounds=(0,1) if groups is not None else np.vstack((np.c_[-x[ids],1-x[ids]],[0,1]))
    res=linprog(np.r_[np.zeros(k),1],A_ub=C,b_ub=np.r_[d,np.zeros(2*k)],A_eq=H,b_eq=e,
                bounds=bounds,method="highs",
                options={"primal_feasibility_tolerance":1e-9,"dual_feasibility_tolerance":1e-9})
    if not res.success:
        return None
    y=x.copy();y[ids]+=res.x[:-1] if groups is None else groups@res.x[:-1]
    return np.clip(y,0,1)


def refit(N, target):
    Q=min(127,math.isqrt(N-1))
    lib=Library(N,12,target)
    truth_check(lib)
    widths={}
    check_budgets(N-1,Q,target,widths)
    x=np.load(OUT/f"witness-{target}-pp-{N}-Q12-C8.npz")["x"]
    seen=set()
    for it in range(16):
        cuts=violations(lib,Q,x,widths,seen)
        if not cuts:
            break
        for name,(q,j),chi,lo,hi in cuts:
            coeff=lib.nodes%q==j if chi is None else chi[lib.nodes%q]
            lib.add(2,name,coeff,lo,hi)
            seen.add(name)
        p=lib.pack(8)
        new=None
        for trial in range(3):
            new=affine_repair(lib,p,x,N+19*it+trial)
            if new is not None:
                break
        if new is None:
            new=projected_witness(lib,p,tries=2).x
        if new is None:
            break
        x=new
    p=lib.pack(8)
    ratio=max_ratio(x*lib.u,lib.nodes,N,Q,widths)
    err=np.max(p.violation(p.values(x))/p.scales)
    assert p.cost[len(x):]@(x[p.pairs[:,0]]*x[p.pairs[:,1]])==0.
    good=ratio<1+1e-9 and err<1e-9
    if good:
        np.savez_compressed(OUT/f"refit-{target}-{N}-Q{Q}.npz",n=lib.nodes,cap=lib.u,x=x)
    return N,target,Q,it,len(seen),ratio,err,"feasible" if good else "not_found"


def main():
    with (OUT/"refit-q.csv").open("w") as out:
        wr=csv.writer(out)
        wr.writerow(("N","target","Q","rounds","extra_rows","new_C2_max_fraction","scaled_error","status"))
        for N in (4096,16384,65536,262144,1000000):
            for target in ("gold","twins"):
                row=refit(N,target)
                wr.writerow(row)
                out.flush()
                print(*row,flush=True)


if __name__=="__main__":
    main()
