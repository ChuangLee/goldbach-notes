"""Stronger D4/D6 inequalities. Replay with NumPy 2.x."""
import contextlib, io, json, math
import numpy as np

with contextlib.redirect_stdout(io.StringIO()) as replay:
    import dimension_replay as base
record=json.loads(replay.getvalue())
ratios={}
for key in ('D8','D9_node','D9_sum','D1'):
    ratios[key]=record['max_equal_error_or_le_ratio'][key]*352/224
    assert ratios[key] <= 1+base.TOL
base.rng=np.random.default_rng(318309886)
samples=0
for m,n in ((2,2),(2,3),(3,3),(3,4),(4,5),(2,6)):
    for rank in (1,2,m*n):
        e=base.positive(m*n,rank)
        e=.99999*e+1e-5*np.eye(m*n)/(m*n)
        for e0,s,t in ((e,m,n),(base.swap(e,m,n),n,m)):
            A,B=base.product_marginal(e0,s,t)
            mu,P=np.linalg.eigh(A)
            lam,Q=np.linalg.eigh(B)
            basis=np.kron(P,Q)
            C=e0-np.kron(A,B)
            U=base.sign(C)
            r=(mu[:,None]/lam[None,:]).ravel()
            V=basis@((basis.conj().T@U@basis)*(np.outer(r,r)>=1))@basis.conj().T
            X=V-np.kron(np.eye(s),base.product_marginal(V,s,t)[1]/s)
            XP=np.einsum('zji,iajb->zab',base.design(s)[0],X.reshape(s,t,s,t))
            law,Bz=base.cond(e0,s,t)
            for G in (base.root(B),base.positive(t)):
                samples+=1
                K=X@np.kron(np.eye(s),G)@X
                R=np.trace(np.kron(np.eye(s),B)@K).real
                Rprod=np.trace(np.kron(A,B)@K).real
                raw=np.einsum('z,zab,zba->',law,XP@G@XP,Bz+B).real
                upper=(5*R+base.op(G)*base.op(X)**2)/((s+1)*(s+2))
                for key,actual,limit in (('product',Rprod,R),('D4',raw,upper)):
                    assert actual <= limit+base.TOL
                    if limit>base.TOL:
                        ratios[key]=max(ratios.get(key,0),float(actual/limit))
            gain=base.phi(B)-law@base.phi(Bz)
            upper=56*math.sqrt(max(s,t))*gain
            score=np.trace(V@C).real**2
            assert score<=upper+base.TOL
            if upper>base.TOL:
                ratios['D6']=max(ratios.get('D6',0),float(score/upper))
print(json.dumps({'seed':318309886,'samples':samples,'max_ratio':{k:round(v,7) for k,v in ratios.items()}},indent=2,sort_keys=True))
