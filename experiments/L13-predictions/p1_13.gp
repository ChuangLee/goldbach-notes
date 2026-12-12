'X;'T;'z;
\\ L13 / P1 (Theorem V of notes/36): f: Z/p -> O=Z_p[zeta], primitive. Exact arithmetic in Z[zeta]; v_pi(alpha)=v_p(Norm(alpha)).
\\ checks: (1) lambda<=kbar-1  (2) n0<=lambda  (3) |E|<=min(n0,lambda)  (4) #{xi: v>=kbar}<=kbar-1  (5) any lambda+1 frequencies hit n0 (equiv. p-|E|>=... i.e. |E|<=lambda)
\\ families: 0 random residues + random pi-multiples off the residual support; 1 F=prod(X-zeta^xi_i)*(X-1-pi^e u)^m*H lifted (many exact zeros, deep roots);
\\           2 F=(X-1)^m*H ; 3 F with factor ((X-1)^2-pi^3) or ((X-1)^3 - pi^2*(X-1) - pi^4) (roots of fractional valuation); 4 kbar=1 or kbar=p
{chk(p,F,tag)= my(Phi=polcyclo(p,'z), z=Mod('z,Phi), pi_=1-z, c=vector(p,i,polcoeff(F,i-1,'X)), cb, kbar, lam, G, v, n0, E, hi);
  \\ reduce F mod X^p-1 first
  my(FX=F*'X,dg); dg=poldegree(FX,'X); c=vector(p,i, sum(j=0,(dg-i)\p, polcoeff(FX,i+j*p,'X))); F=sum(i=1,p,c[i]*'X^(i-1))+0*'X;
  cb=vector(p,i, lift(Mod(subst(lift(c[i]+0*z),'z,1),p)));  \\ residue mod pi: zeta->1
  kbar=sum(i=1,p,cb[i]!=0); if(kbar==0, return([0,0,0,0,0,-1]));
  G=Mod(1,p)*sum(i=1,p,cb[i]*(1+'T)^(i-1)); lam=valuation(lift(G),'T);
  v=vector(p,xi, my(a=sum(i=1,p,c[i]*z^((i-1)*(xi-1)))); if(a==0, 10^6, valuation(norm(a),p)));
  n0=vecmin(v); E=sum(i=1,p,v[i]>n0); hi=sum(i=1,p,v[i]>=kbar);
  my(bad=0); if(lam>kbar-1,bad=1); if(n0>lam,bad=2); if(E>min(n0,lam),bad=3); if(hi>kbar-1,bad=4);
  if(bad, print("VIOLATION type ",bad," p=",p," fam=",tag," kbar=",kbar," lam=",lam," n0=",n0," E=",E," v=",v));
  [kbar,lam,n0,E,hi,bad];}
{rndO(p,J)= my(z=Mod('z,polcyclo(p,'z))); sum(j=0,J-1, random(p)*(1-z)^j);}
{fam(p,t)= my(z=Mod('z,polcyclo(p,'z)), pi_=1-z, F);
  if(t==0, my(k=1+random(p), pr=numtoperm(p,random(p!))); F=sum(i=1,p, 'X^(pr[i]-1)*if(i<=k, (1+random(p-1))+pi_*rndO(p,3), pi_*rndO(p,3))); return(F));
  if(t==1, my(a=random(5),m=random(4),e=1+random(4),d=random(4), pr=numtoperm(p,random(p!))); F=prod(i=1,a,'X-z^(pr[i]))*('X-1-pi_^e*(1+random(p-1)))^m*(1+sum(i=1,d,'X^i*rndO(p,2))); return(F));
  if(t==2, my(m=random(p),d=random(3)); F=('X-1)^m*(1+random(p-1)+sum(i=1,d,'X^i*rndO(p,2))); return(F));
  if(t==3, my(d=random(3),pr=numtoperm(p,random(p!)),a=random(3)); F=(('X-1)^2-pi_^3)^(1+random(2))*(('X-1)^3-pi_^2*('X-1)-pi_^4)^random(2)*prod(i=1,a,'X-z^(pr[i]))*(1+sum(i=1,d,'X^i*rndO(p,2))); return(F));
  if(t==4, if(random(2), F='X^random(p)*(1+random(p-1))+pi_*sum(i=0,p-1,'X^i*rndO(p,2)), F=sum(i=0,p-1,'X^i*((1+random(p-1))+pi_*rndO(p,2)))); return(F));}
setrand(131);
{forprime(p=eval(getenv("PLO")),eval(getenv("PHI")), for(t=0,4, my(N=eval(getenv("NN")),bad=0,mxE=0,mxn0=0,tightE=0,tightL=0,tightN=0,cnt=0);
   for(i=1,N, my(r=chk(p,fam(p,t),t)); if(r[6]<0,next); cnt++; if(r[6]>0,bad++); mxE=max(mxE,r[4]); mxn0=max(mxn0,r[3]);
      if(r[4]==min(r[3],r[2])&&r[4]>0,tightE++); if(r[2]==r[1]-1,tightL++); if(r[3]==r[2]&&r[2]>0,tightN++));
   print("p=",p," family=",t,": primitive tested=",cnt," violations=",bad," max n0=",mxn0," max|E|=",mxE," #(lam=kbar-1)=",tightL," #(n0=lam>0)=",tightN," #(|E|=min(n0,lam)>0)=",tightE)));}
quit;
