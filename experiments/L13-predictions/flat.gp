\\ L13: flat-limit order G_k(Q) = ord_eps det( exp(eps*Q(r_a,s_b)) ) at random integer nodes (exact, Q[[eps]]),
\\ versus pi-adic valuation of det(zeta_p^{Q(r_a,s_b)}) at the SAME integer nodes; and whether p divides the leading coefficient d_g.
\\ Transfer lemma (notes/38 §3): v_pi >= g always, v_pi = g iff p does not divide d_g.
G(Q,R,S,prec)={my(k=#R,D=matdet(matrix(k,k,i,j,exp(eps*Q(R[i],S[j])+O(eps^prec))))); if(D==0,[-1,0],[valuation(D,eps),polcoeff(D,valuation(D,eps),eps)])};
val(p,Q,R,S)={my(k=#R,D=matdet(matrix(k,k,i,j,Mod(1,p)*(1-t)^(Q(R[i],S[j])%p)))); D=lift(D)%(t^(p-1)); if(D==0,-1,valuation(D,t))};
L={[ ["xy",(a,b)->a*b], ["xy(x+y)",(a,b)->a*b*(a+b)], ["x^2y^2+xy",(a,b)->a^2*b^2+a*b], ["x^3y+xy^3",(a,b)->a^3*b+a*b^3], ["x^2y",(a,b)->a^2*b],
 ["x^2y+xy^2+xy",(a,b)->a^2*b+a*b^2+a*b], ["x^3y^2+x^2y^3",(a,b)->a^3*b^2+a^2*b^3], ["x^2y^2+x^2y+xy^2",(a,b)->a^2*b^2+a^2*b+a*b^2], ["x^2y+y^2",(a,b)->a^2*b+b^2],
 ["x^3+y^3+xy",(a,b)->a^3+b^3+a*b], ["x^2+y^2",(a,b)->a^2+b^2], ["x^2y^2+2x^2y+2xy^2+4xy",(a,b)->a^2*b^2+2*a^2*b+2*a*b^2+4*a*b] ]};
setrand(5); p=eval(getenv("PP")); TR=eval(getenv("TR"));
{for(i=1,#L, my(Q=L[i][2],gs=vector(7),ok=0,tot=0,bad=0,eqc=0);
  for(k=2,7, my(gmin=10^9);
    for(tt=1,TR, my(pr=numtoperm(p,random(p!)),ps=numtoperm(p,random(p!)),R=vector(k,a,pr[a]-1),S=vector(k,a,ps[a]-1),g=G(Q,R,S,40),v=val(p,Q,R,S));
      if(g[1]<0, if(v>=0,bad++;print("  BAD: D==0 but minor nonzero ",L[i][1],R,S)); next);
      gmin=min(gmin,g[1]); tot++;
      my(unit=(valuation(g[2],p)==0));
      if(g[1]<p-1, if(unit, if(v==g[1],ok++;eqc++, bad++;print("  BAD(unit but v!=g) ",L[i][1]," ",R,S," g=",g[1]," v=",v)), if(v<0||v>g[1],ok++, bad++;print("  BAD(nonunit but v<=g) ",L[i][1]," ",R,S," g=",g[1]," v=",v))), ok++));
    gs[k]=if(gmin==10^9,"inf",gmin));
  print(L[i][1]," p=",p,": G_k (k=2..7) = ",vecextract(gs,"2.."),"   lemma checks ok=",ok,"/",tot,"  (v=g cases: ",eqc,")  bad=",bad));}
quit;
