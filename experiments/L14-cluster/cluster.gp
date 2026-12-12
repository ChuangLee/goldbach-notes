default(parisizemax,3000000000);default(threadsizemax,1000000000);default(nbthreads,1);
\\ L14: 1-cluster of the matching polynomial P_A(x)=det(x^{a_ij}).
\\ Checks:  v_{pi_n}(det zeta_{p^n}^A) = phi(p^n)*mu + g + sum_{slopes s>0 of h} min(1, phi(p^n)*s)
\\ whenever 1/phi(p^n) is not a slope of NP(h),  h(T)=P_A(1-T)/T^g ; otherwise ">=".
matpoly(A)={my(k=matsize(A)[1],m=vecmin(concat(Vec(A))));matdet(matrix(k,k,i,j,x^(A[i,j]-m)))};
\\ returns [g, mu, slopes(list of positive slopes with mult), lambda]
cluster(P,p)={my(g,h,mu,c,N,pts,sl=List(),lam);
  if(P==0,return(0));
  h=subst(P,x,1-x); g=valuation(h,x); h=h/x^g;
  mu=valuation(content(h),p); h=h/p^mu;
  c=Vecrev(h); N=#c;
  \\ lambda' = first index with unit coeff
  lam=0; while(valuation(c[lam+1],p)>0,lam++);
  \\ lower convex hull of points (n, v_p(c_n)) for n=0..lam
  pts=vector(lam+1,n,valuation(c[n],p));
  my(i=0); while(i<lam, my(best=-1,bs=10^9); for(j=i+1,lam, if(c[j+1]!=0, my(s=(pts[j+1]-pts[i+1])/(j-i)); if(s<=bs,bs=s;best=j))); for(t=1,best-i,listput(sl,-bs)); i=best);
  [g,mu,Vec(sl),g+lam]};
predict(cl,p,n)={my(e=eulerphi(p^n),s=cl[3],gen=1,tot); tot=e*cl[2]+cl[1]+sum(i=1,#s,min(1,e*s[i])); for(i=1,#s,if(e*s[i]==1,gen=0)); [tot,gen]};
actual(P,p,n)={my(r=polresultant(P%(x^(p^n)-1),polcyclo(p^n,x)));if(r==0,oo,valuation(r,p))};
check(A,p,nmax,tag)={my(P=matpoly(A),cl,pr,ac,ok=1,row);
  if(P==0,return([tag,"P=0"]));
  cl=cluster(P,p); row=List();
  for(n=1,nmax,pr=predict(cl,p,n);ac=actual(P,p,n);
    if(pr[2]&&ac!=pr[1],ok=0); if(!pr[2]&&ac<pr[1],ok=0); listput(row,[ac,pr[1],pr[2]]));
  [ok,cl[1],cl[2],cl[4],Vec(row),cl[3]]};
{
bad=0;tot=0;strict=0;nong=0;mono=0;
forprime(p=3,5,
 for(k=2,3,
  for(trial=1,120,
   my(fam=trial%4,A,R,S);
   R=vector(k,i,random(3*p^2));S=vector(k,i,random(3*p^2));
   if(fam==0, A=matrix(k,k,i,j,R[i]*S[j]));                       \\ Fourier, 1-dim, any level
   if(fam==1, A=matrix(k,k,i,j,(R[i]%p)^2*(S[j]%p)+(R[i]%p)*(S[j]%p)^2));         \\ polynomial phase
   if(fam==2, my(R2=vector(k,i,random(p)),S2=vector(k,i,random(p)));A=matrix(k,k,i,j,(R[i]%p)*(S[j]%p)+R2[i]*S2[j])); \\ 2-dim Fourier, lifts
   if(fam==3, A=matrix(k,k,i,j,random(2*p)));                     \\ random integer matrix
   my(res=check(A,p,3,fam)); if(#res==2,next);
   tot++; if(!res[1],bad++;print("FAIL ",p," ",A," ",res));
   my(v=res[5]); if(v[1][1]!=oo&&v[1][1]>res[2],strict++);
   for(n=1,3,if(!v[n][3],nong++));
   if(v[1][1]!=oo&&v[2][1]!=oo&&v[3][1]!=oo&&!(res[2]<=v[1][1]&&v[1][1]<=v[2][1]&&v[2][1]<=v[3][1]&&(res[3]>0||v[3][1]<=res[4])),mono++;print("NONMONO ",p," ",res));
)));
print("total=",tot," fail=",bad," strict(v1>g)=",strict," nongeneric level-hits=",nong," chain violations=",mono);
\\ a few displayed examples
print(check([0,0;0,1],2,3,"H2"));
print(check(matrix(3,3,i,j,[0,1,5][i]*[0,1,2][j]),5,3,"R collides mod 5"));
print(check(matrix(4,4,i,j,[0,1,2,3][i]^3+[0,1,2,5][j]^3+[0,1,2,3][i]*[0,1,2,5][j]),7,3,"x^3+y^3+xy"));
}
quit
