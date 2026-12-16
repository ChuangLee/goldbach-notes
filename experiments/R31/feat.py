import sys, numpy as np, json
d=np.loadtxt(sys.argv[1]); n,om,m8,v2h,u,v2hr,d2,d3,d10,ln,kr,h,hr=d.T
lam=(-1)**om; out={'rows':len(n),'Omega_hist':{int(k):int((om==k).sum()) for k in np.unique(om)}}
def z(f,mask=None):
    mask=np.ones(len(n),bool) if mask is None else mask
    a=f[mask]-f[mask].mean(); b=lam[mask]-lam[mask].mean()
    s=a.std()*b.std()
    return 0.0 if s==0 else round(float((a*b).mean()/s*np.sqrt(mask.sum())),2)
comp=om>=2
feats={'v2h_mod2':(-1)**v2h,'v2h':v2h,'pell_norm':u,'v2hreal_mod2':(-1)**v2hr,'dig2':d2,'dig3':d3,'dig10':d10,'euclid_len':ln,'kron_N':kr,
 'L1':h/np.sqrt(n),'logR':-np.log(hr+0.0)}
out['z_all']={k:z(v) for k,v in feats.items()}
out['z_composite']={k:z(v,comp) for k,v in feats.items()}
# conditional on residue class mod 8 (remove genus-trivial class effects)
out['z_comp_by_mod8']={k:[z(v,comp&(m8==c)) for c in (1,3,5,7)] for k,v in feats.items()}
# exactness of genus law
out['genus_law_min_v2h_minus_om']=float((v2h-om).min()); out['frac_v2h_eq_low']={int(k):round(float(((v2h-om)[om==k]==(v2h-om)[om==k].min()).mean()),3) for k in np.unique(om)}
out['pell_minus1_rate']={int(k):round(float((u[om==k]==-1).mean()),3) for k in np.unique(om)}
print(json.dumps(out,indent=1))
