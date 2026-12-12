"""Finite integer certificate for the full, target-zero C8 matrix at N=2310."""
import argparse
import csv
import numpy as np
from scipy.linalg import qr
from hierarchy import Library, arithmetic
from verify import box, S, log_box, c5_coefficients, solve_interval, inequalities
from run import OUT

N=2310
D=10**14
PATH=OUT/"certificate-2310-matrix.npz"


def generate():
    lib=Library(N,12);p=lib.pack(8)
    f=np.load(OUT/"completed-2310-C8.npz")
    x,Y=f["x"],f["Y"]
    Z=np.block([[np.ones((1,1)),x[None,:]],[x[:,None],Y]])
    center=np.rint(Z*D).astype(np.int64)
    for i,j in lib.edges:
        center[i+1,j+1]=center[j+1,i+1]=0
    H=np.rint(10**7*np.linalg.cholesky(center.astype(float)/D-1e-4*np.eye(len(Z)))).astype(np.int64)
    eq=p.lo==p.hi
    A=p.A[eq].toarray()/p.scales[eq,None]
    pivots=lib.nodes[qr(A,pivoting=True)[2][:sum(eq)]]
    np.savez_compressed(PATH,n=lib.nodes,center=center,H=H,pivots=pivots)


def check():
    lib=Library(N,12);X=N-1
    spf,base,mu,_,_,_=arithmetic(X)
    data=np.load(PATH,allow_pickle=False)
    A,H,piv=data["center"],data["H"],data["pivots"]
    assert np.array_equal(data["n"],lib.nodes) and len(piv)==len(set(piv))==6
    m=len(lib.nodes)+1
    assert A.dtype==H.dtype==np.int64 and A.shape==H.shape==(m,m)
    assert np.array_equal(A,A.T) and A[0,0]==D and np.all(A>=0) and np.all(A<=D)
    xx=A[0,1:];Y=A[1:,1:]
    for i,j in lib.edges:
        assert Y[i,j]==0
    cap=[2*log_box(v) if v else box(0) for v in base]
    nodes=lib.nodes
    def moment(i,j):
        a,b=lib.pos[i],lib.pos[j]
        return box(0) if min(a,b)<0 else cap[i]*cap[j]*(box(int(Y[a,b]))/D)
    # Each equality is lin_r . normalized_x + offset_r = 0 with Y held fixed.
    linear=[{} for _ in range(6)]
    offsets=[box(0) for _ in linear]
    for i in nodes:
        t=N-i; side=int(i>X//2)
        for r,cut in ((side,lib.cut),(side+2,1)):
            h,c=c5_coefficients(t,cut,spf,mu)
            linear[r][i]=cap[i]*h
            offsets[r]-=sum((v*moment(i,d) for d,v in c.items()),box(0))
        linear[4][i]=(X//i)*cap[i]
        linear[5][i]=(X//i)*cap[i]*log_box(i)
        for b in nodes[:np.searchsorted(nodes,X//i,side="right")]:
            offsets[5]+=(X//(i*b))*moment(i,b)
    offsets[4]-=sum((log_box(i) for i in range(1,N)),box(0))
    offsets[5]-=sum((log_box(i)*log_box(i) for i in range(1,N)),box(0))
    x={i:box(int(xx[lib.pos[i]]))/D for i in nodes}
    residual=[c+sum((v*x[i] for i,v in row.items()),box(0)) for c,row in zip(offsets,linear)]
    delta=solve_interval([[row.get(i,box(0)) for i in piv] for row in linear],[-r for r in residual])
    ds=sum(d.absolute().hi for d in delta)
    for i,d in zip(piv,delta):
        x[i]+=d
    for c,row in zip(offsets,linear):
        checkrow=c+sum((v*x[i] for i,v in row.items()),box(0))
        assert checkrow.lo<=0<=checkrow.hi
    # In each normalized box at most two x terms change. Y is fixed exactly.
    slack=int(min(xx.min(),D-xx.max(),(xx[:,None]-Y).min(),(Y+D-xx[:,None]-xx[None,:]).min()))
    assert slack*S>2*ds*D
    weights=[cap[i]*x.get(i,box(0)) for i in range(N)]
    inequalities(lib,weights,8,rank_one=False)
    # All following matrix products and row sums must fit in signed int64.
    bound=int(abs(H).max())
    assert m*bound**2+D+10**10<2**62
    E=A-10**10*np.eye(m,dtype=np.int64)-H@H.T
    assert m*int(abs(E).max())<2**62
    norm=int(np.abs(E).sum(axis=1).max())
    assert norm*S+ds*D < 10**10*S
    lower=1e-4-norm/D-ds/S
    with (OUT/"matrix-2310-audit.csv").open("w") as out:
        wr=csv.writer(out)
        wr.writerow(("dimension","scale","factor_residual_infinity_numerator","correction_l1_upper",
                     "min_box_slack_before_correction","min_normalized_marginal_lower","eigenvalue_lower_rounded_down"))
        marginal=(int(xx.min())*S-ds*D)*10**8//(D*S)
        wr.writerow((m,D,norm,ds/S,slack/D,marginal/10**8,int(lower*10**10)/10**10))
    print("verified full matrix",m,"eigenvalue lower",lower)


if __name__=="__main__":
    parser=argparse.ArgumentParser(description=__doc__)
    parser.add_argument("--regenerate",action="store_true")
    args=parser.parse_args()
    if args.regenerate:
        generate()
    check()
