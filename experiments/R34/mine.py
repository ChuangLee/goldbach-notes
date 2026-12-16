"""R34 bit-law miner. Rows: odd squarefree n. Columns: low bits of integer invariants from
different domains (class groups, modular forms, partitions, permutations, orders, divisor sums).
A law is an exact F_2-linear relation among columns (with pairwise ANDs of a core set allowed).
For each target bit: is it in the F_2 span of the other columns on all rows? Train on the first
60 percent of rows, verify on the rest."""
import sys, json, itertools, numpy as np
D=np.array([[int(t) for t in l.split()] for l in open('experiments/R34/inv.txt')],dtype=object)
n=D[:,0].astype(np.int64); N=len(n)
def inv_count(v):
    v=np.asarray(v,dtype=np.int64); B=512; tot=0; prev=np.empty(0,dtype=np.int64)
    for s in range(0,len(v),B):
        b=v[s:s+B]
        tot+=int((len(prev)-np.searchsorted(prev,b,side='right')).sum())
        tot+=int(np.triu(b[:,None]>b[None,:],1).sum())
        prev=np.sort(np.concatenate([prev,b]))
    return tot
def powmod(x,e,m):
    r=np.ones_like(x); b=x%m
    while e:
        if e&1: r=r*b%m
        b=b*b%m; e>>=1
    return r
def seqs(m):
    x=np.arange(m,dtype=np.int64); d={}
    for k in (3,5,7): d[f'Inv(x^{k})']=powmod(x,k,m)
    d['Inv(x^n)']=powmod(x,m,m)
    for g in (2,3):
        v=np.ones(m,dtype=np.int64)
        for i in range(1,m): v[i]=v[i-1]*g%m
        d[f'Inv({g}^x)']=v
    v=np.ones(m,dtype=np.int64)
    for i in range(1,m): v[i]=v[i-1]*i%m
    d['Inv(x!)']=v
    d['Inv(x^2)']=x*x%m
    return d
cols={}
def addbits(name,vals,bits):
    vals=[int(v) for v in vals]
    for b in bits: cols[f'{name}.b{b}']=np.array([(v>>b)&1 for v in vals],dtype=np.uint8)
def v2(x):
    x=int(x); c=0
    while x and x%2==0: x//=2; c+=1
    return c
addbits('n',n,(1,2,3)); addbits('omega',D[:,1],(0,1))
addbits('h_imag',D[:,3],(0,1,2)); addbits('v2(h_imag)',[v2(x) for x in D[:,3]],(0,1))
addbits('h_real',D[:,4],(0,1,2)); addbits('v2(h_real)',[v2(x) for x in D[:,4]],(0,1))
addbits('phi/4',[x//4 for x in D[:,5]],(0,1)); addbits('v2(phi)',[v2(x) for x in D[:,5]],(0,1,2))
addbits('sigma',D[:,6],(1,2,3)); addbits('p(n)',D[:,7],(0,1,2)); addbits('tau(n)',D[:,8],(0,1,2,3))
addbits('a_n(11a)',D[:,9],(0,1,2)); addbits('a_n(37a)',D[:,10],(0,1,2))
addbits('ord_n(2)',D[:,11],(0,1,2)); addbits('v2(ord_n(2))',[v2(x) for x in D[:,11]],(0,1))
addbits('v2(carmichael)',[v2(x) for x in D[:,12]],(0,1,2)); addbits('sigma3',D[:,13],(1,2,3))
addbits('F_n mod n',D[:,14],(0,1)); addbits('C(2n,n)',D[:,15],(1,2,3)); addbits('d(n(n+1))',D[:,16],(1,2,3))
S={}
for m in n:
    for k,v in seqs(int(m)).items(): S.setdefault(k,[]).append(inv_count(v))
for k,v in S.items(): addbits(k,v,(0,1,2))
core=['n.b1','n.b2','omega.b0','omega.b1','v2(h_imag).b0','v2(phi).b0','Inv(x^7).b0','Inv(x^n).b0']
for a,b in itertools.combinations(core,2): cols[f'({a}&{b})']=cols[a]&cols[b]
cols['1']=np.ones(N,dtype=np.uint8)
names=list(cols); M=np.array([cols[k] for k in names],dtype=np.uint8).T
tr=int(N*0.6)
def solve(A,t):
    A=A.copy()%2; t=t.copy()%2; r=0; piv=[]; m,c=A.shape
    for j in range(c):
        p=np.nonzero(A[r:,j])[0]
        if len(p)==0: continue
        p=p[0]+r
        if p!=r: A[[r,p]]=A[[p,r]]; t[[r,p]]=t[[p,r]]
        rows=np.nonzero(A[:,j])[0]; rows=rows[rows!=r]
        A[rows]^=A[r]; t[rows]^=t[r]; piv.append(j); r+=1
        if r==m: break
    if t[r:].any(): return None
    x=np.zeros(c,dtype=np.uint8)
    for i,j in enumerate(piv): x[j]=t[i]
    return x
out={'rows':N,'columns':len(names),'laws':{},'no_law':[]}
family=lambda k: k.split('.b')[0]
for ti,t in enumerate(names):
    if t=='1' or t.startswith('('): continue
    keep=[i for i,k in enumerate(names) if i!=ti and not (k.startswith('(') and t in k)]
    # two passes: (a) all other columns  (b) excluding the target's own family (other bits of the same invariant)
    for tag,kk in (('any',keep),('cross',[i for i in keep if family(names[i])!=family(t) and family(t) not in names[i]])):
        x=solve(M[:tr][:,kk],M[:tr,ti])
        if x is None: continue
        pred=(M[tr:][:,kk]@x)%2; acc=float((pred==M[tr:,ti]).mean())
        if acc==1.0:
            # greedy sparsify
            sup=[kk[i] for i in np.nonzero(x)[0]]
            changed=True
            while changed:
                changed=False
                for drop in list(sup):
                    rest=[s for s in sup if s!=drop]
                    y=solve(M[:,rest],M[:,ti]) if rest else None
                    if y is not None: sup=[rest[i] for i in np.nonzero(y)[0]]; changed=True; break
            out['laws'].setdefault(t,{})[tag]=[names[i] for i in sup]
        else:
            out['laws'].setdefault(t,{})[tag+'_overfit_acc']=round(acc,3)
    if t not in out['laws'] or not any(k in out['laws'][t] for k in ('any','cross')): out['no_law'].append(t)
json.dump(out,open('experiments/R34/mine.json','w'),indent=0,ensure_ascii=False)
for t,v in out['laws'].items():
    for tag in ('cross','any'):
        if tag in v: print(f'{t:20s} [{tag}] = XOR of {v[tag]}')
print('no exact law:',len(out['no_law']),'of',sum(1 for k in names if k!="1" and not k.startswith("(")))
