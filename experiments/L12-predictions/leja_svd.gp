\\ P3: archimedean translation. Square Vandermonde V=(x_i^(j-1)), nodes in closed unit disc, arbitrary multi-scale clustering.
\\ H_j = max over j-subsets U of prod_{a<b in U}|x_a-x_b| ; prediction  sigma_j ~ H_j/H_{j-1} with constants depending on k only.
default(realprecision,400);
H(X,j)={my(k=#X,best=0);if(j<=1,return(1.));forsubset([k,j],U,my(pr=1.);for(a=1,j,for(b=a+1,j,pr*=abs(X[U[a]]-X[U[b]])));if(pr>best,best=pr));best};
sv(X)={my(k=#X,V=matrix(k,k,i,j,X[i]^(j-1)),G=conj(V)~*V,r=polroots(charpoly(G)));vecsort(apply(t->sqrt(abs(real(t))),r),,4)};
\\ random hierarchical configuration on the unit circle: tree with scales eps1 >> eps2 >> ...
cfg(k,sc)={my(th=vector(k,i,0.),g=vector(k,i,1));
  for(l=1,#sc, my(lab=vector(k,i,random(2))); for(i=1,k, th[i]+= sc[l]*(lab[i]+ (l==#sc)*i/k + random(1.)/3)*g[i]); for(i=1,k,if(random(3)==0,g[i]=0)));
  vector(k,i,exp(I*th[i]))};
run(k,trials)={my(lo=1e300,hi=0,worstcond=0);
  for(t=1,trials, my(e1=10.^(-random(8)-1), e2=e1*10.^(-random(10)-1), e3=e2*10.^(-random(12)-1), X=cfg(k,[1.,e1,e2,e3]),ok=1);
    for(a=1,k,for(b=a+1,k,if(abs(X[a]-X[b])<1e-60,ok=0))); if(!ok,next);
    my(s=sv(X),h=vector(k+1,j,H(X,j-1)));
    worstcond=max(worstcond,log(s[1]/s[k])/log(10));
    for(j=1,k, my(rho=s[j]*h[j]/h[j+1]); lo=min(lo,rho); hi=max(hi,rho)));
  print("k=",k," trials=",trials,":  min rho=",precision(lo,9),"  max rho=",precision(hi,9),"   (rho_j = sigma_j*H_{j-1}/H_j),  largest log10 cond = ",precision(worstcond,6))};
setrand(12); run(3,200); run(4,200); run(5,100); run(6,40);
quit;
