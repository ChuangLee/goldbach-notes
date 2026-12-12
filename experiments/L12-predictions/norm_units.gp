\\ P4: |N(det F[R,S])| = p^binom(k,2) * n(R,S), n integer coprime to p.  Test: n==1 <=> R or S arithmetic progression mod p.
isAP(T,p)={my(k=#T,s=Set(T));if(k<=2||k>=p-2,return(1));for(i=1,k,for(d=1,p-1,my(ok=1);for(j=0,k-1,if(!setsearch(s,(T[i]+j*d)%p),ok=0;break));if(ok,return(1))));0};
run(p,kmax)={my(Phi=polcyclo(p),z=Mod(x,Phi));
 for(k=2,kmax,my(tot=0,bad=0,nunit=0,nap=0,unitnotap=0,apnotunit=0,mn=0,ex=0);
  forsubset([p-2,k-2],a,my(R=concat([0,1],vector(k-2,i,a[i]+1)));
   forsubset([p-2,k-2],b,my(S=concat([0,1],vector(k-2,i,b[i]+1)));
    my(D=matdet(matrix(k,k,i,j,z^(R[i]*S[j]))),N=abs(norm(D)),v=valuation(N,p),n=N/p^v);
    tot++; if(v!=binomial(k,2),bad++);
    my(ap=isAP(R,p)||isAP(S,p)); if(ap,nap++); if(n==1,nunit++);
    if(n==1&&!ap,unitnotap++; if(!ex,ex=[R,S]));
    if(n!=1&&ap,apnotunit++);
  ));
  print("p=",p," k=",k,": pairs(normalized 0,1 in R,S)=",tot,"  valuation!=C(k,2): ",bad,"  n=1: ",nunit,"  AP pairs: ",nap,"  n=1 but not AP: ",unitnotap,"  AP but n!=1: ",apnotunit, if(ex,Str("  first non-AP unit example: ",ex),""));
 )};
run(7,5); run(11,4); run(13,3);
quit;
