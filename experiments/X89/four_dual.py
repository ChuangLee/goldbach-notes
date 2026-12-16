from four_lp import *
from itertools import combinations
def mass(t,B):
 return B/prod(t)/prod(factorial(j) for j in Counter(t).values())
def trial(B,theta,cap=1.,details=False):
 assert B%2==1
 K=int(B*theta)
 D=B-K
 def core(t):return max(t)<D
 sets={k:list(partitions(B,k)) for k in (2,3,4)}
 c2=sets[2]; M2=np.array([mass(t,B) for t in c2])
 c3=[t for t in sets[3] if core(t)]
 c4=[t for t in sets[4] if core(t)]
 all3=sets[3]
 ind3={t:i for i,t in enumerate(all3)}
 M3=np.array([mass(t,B) for t in all3])
 M4=np.array([mass(t,B) for t in c4])
 m3=np.array([mass(t,B) for t in c3])
 A=.5/sum(m3)
 n2=np.zeros(len(c2))
 for t,v in zip(c3,m3):
    for i in t: n2[i-1]+=A*v
 n2/=M2
 n3=np.array([A if core(t) else 0 for t in all3])
 u=np.zeros(len(c3)+len(c4));u[:len(c3)]=2*m3
 t2=[]; t3=[]
 for j,t in enumerate(c3):
    for i in t:t2.append((i-1,j,m3[j]))
    t3.append((ind3[t],j,m3[j]))
 for k,t in enumerate(c4):
    j=len(c3)+k
    deg=[0]*4;d=0
    for a,b in combinations(range(4),2):
        s=t[a]+t[b]
        if s<=K:
            deg[a]+=1;deg[b]+=1
            z=tuple(sorted((t[a],t[b],B-s)))
            t3.append((ind3[z],j,M4[k]))
            if B-s<=K and s<B/2:
                t2.append((s-1,j,M4[k]))
                d+=1
    assert sum(deg)==6+2*d
    u[j]=2*d*M4[k]
    for i,x in enumerate(t):
        if deg[i]!=1:t2.append((x-1,j,(deg[i]-1)*M4[k]))
 def matrix(entries,ref):
    i,j,v=zip(*entries)
    return sp.csr_matrix((np.array(v)/ref[np.array(i)],(i,j)),shape=(len(ref),len(u)))
 H2=matrix(t2,M2)
 H3=matrix(t3,M3)
 cons=[H3]
 rhs=[np.where(n3>0,1,min(1,1/A))]
 # h3_min is aux scalar
 def aux(x):
    return sp.hstack([x,sp.csr_matrix((x.shape[0],1))])
 cons=[aux(H3)]
 sel=np.flatnonzero(n3>0)
 cons.append(sp.hstack([-H3[sel],np.ones((len(sel),1))]));rhs.append(np.zeros(len(sel)))
 cons.append(sp.hstack([-A*H2,-n2[:,None]]));rhs.append(1-A*n2)
 nn=len(n2)
 sel1,sel2=np.triu_indices(nn)
 z=sp.diags(n2[sel1])@H2[sel2]+sp.diags(n2[sel2])@H2[sel1]
 cons.append(aux(z));rhs.append(1+n2[sel1]*n2[sel2])
 rhs=cap*np.concatenate(rhs)
 bd=[(0,None)]*len(c3)+[(0,cap/max(n2))]*len(c4)+[(0,None)]
 obj=np.r_[-u,0]
 lp=linprog(obj,A_ub=sp.vstack(cons,format='csr'),b_ub=rhs,bounds=bd,method='highs-ipm')
 print('B,K,A,maxn2,n3,n4,total',B,K,round(A,5),round(max(n2),5),len(c3),len(c4),-lp.fun if lp.success else lp.message,flush=True)
 if details and lp.success:
    h2=H2@lp.x[:-1];h3=H3@lp.x[:-1]
    print('from3',-lp.x[:len(c3)]@obj[:len(c3)],'from4',-lp.x[len(c3):]@obj[len(c3):],flush=True)
    for t,n,h in zip(c2,n2,h2):print(t,round(n,3),round(h,3))
    print('h3min',np.min(h3[sel]),'h3max',np.max(h3[sel]))
 return lp
if __name__=='__main__':
 for B in map(int,sys.argv[1:]):
  for t in [17/33,.53,.54,6/11,5/9,.57]:trial(B,t)
