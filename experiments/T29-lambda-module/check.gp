\\ Run from any directory with gp -q -f PATH/check.gp.
\\ x is the Fourier variable. All polynomial and cyclotomic arithmetic is exact.
default(parisizemax,128000000);
schedule(Y, p, depth=0) = {
  if(#Y <= 1, return(vector(#Y,i,[0,Y[i]])));
  my(modulus=p^(depth+1), classes=Set(vector(#Y,i,Y[i]%modulus)));
  my(entries=List());
  for(i=1,#classes,
    my(C=select(a->a%modulus==classes[i],Y), sub=schedule(C,p,depth+1));
    for(j=1,#sub, listput(entries,sub[j])));
  my(merged=vecsort(Vec(entries),[1,2]));
  if(depth, for(i=1,#merged, merged[i][1]+=i-1));
  merged;
}
ordered(Y,p)={
  my(D=Set(Y));
  if(!#D,return([]));
  D=vector(#D,i,D[i]-D[1]);
  my(L=schedule(D,p));
  vector(#L,i,L[i][2]);
}
fourier(R,S,z)=matrix(#R,#S,i,j,z^(R[i]*S[j]));
localintegral(f,p)=subst(denominator(f),x,1)%p != 0;

\\ A2: interlacing shapes, recorded as strictly increasing exponents.
tableweight(rows,cols)={
  my(n=#rows);
  if(!n,return(1));
  if(n==1,return(x^(rows[1]*cols[1])));
  my(total=0, bounds=vector(n-1,i,[rows[i],rows[i+1]-1]));
  forvec(c=bounds,
    my(degree=vecsum(rows)-vecsum(c)-(n-1));
    total+=x^(degree*cols[n])*tableweight(Vec(c),cols[1..n-1]));
  total;
}
tableminor(rows,cols)={
  my(U=vecsort(rows),V=vecsort(cols));
  tableweight(U,V)*prod(i=1,#V,prod(j=i+1,#V,x^V[j]-x^V[i]));
}
\\ A3 with integral Bareiss numerators. Return [first failed order or 0, finite factors].
prefixform(R,S,p)={
  my(A=fourier(ordered(R,p),ordered(S,p),x), dims=matsize(A));
  my(last=1, factors=List());
  for(j=1,min(dims[1],dims[2]),
    my(m=matsize(A)[1],n=matsize(A)[2],pivot=A[1,1]);
    for(i=1,m, for(c=1,n,
      if(!localintegral(A[i,c]/pivot,p),return([j,Vec(factors)]))));
    listput(factors,pivot/last);
    A=matrix(m-1,n-1,i,c,(pivot*A[i+1,c+1]-A[i+1,1]*A[1,c+1])/last);
    last=pivot);
  [0,Vec(factors)];
}

\\ Reference: independent full determinantal ideals, with no prescribed ordering.
allideals(R,S,p)={
  my(U=Set(R),V=Set(S));
  if(!#U || !#V,return([0,[]]));
  U=vector(#U,i,U[i]-U[1]); V=vector(#V,i,V[i]-V[1]);
  my(A=fourier(U,V,x),last=1,factors=List());
  for(j=1,min(#U,#V),
    my(items=List(),g=0,principal=0);
    forsubset([#U,j],rows, forsubset([#V,j],cols,
      my(a=matdet(vecextract(A,rows,cols)));
      listput(items,a); g=gcd(g,a)));
    for(i=1,#items, if(subst(items[i]/g,x,1)%p,principal=1;break));
    if(!principal,return([j,Vec(factors)]));
    listput(factors,g/last); last=g);
  [0,Vec(factors)];
}

\\ D2: peel unit pivots; lift gives the exact degree < phi(p^n) power-basis coordinates.
fibres(R,S,p,n)={
  my(P=polcyclo(p^n,x),z=Mod(x,P),A=fourier(R,S,z),level=0,out=List());
  my(nrows=#R,ncols=#S);
  while(nrows && ncols,
    my(row=0,col=0,alive=0);
    for(i=1,nrows, for(j=1,ncols,
      if(A[i,j], alive=1;
        if(subst(lift(A[i,j]),x,1)%p, row=i;col=j;break(2)))));
    if(!alive, for(i=1,min(nrows,ncols),listput(out,+oo));break);
    if(!row,A=A/(1-z);level++;next);
    listput(out,level);
    my(rows=select(i->i!=row,[1..nrows]),cols=select(j->j!=col,[1..ncols]));
    A=matrix(#rows,#cols,i,j,A[rows[i],cols[j]]-A[rows[i],col]*A[row,cols[j]]/A[row,col]);
    nrows--; ncols--);
  Vec(out);
}
normval(a,p)=if(a,valuation(norm(a),p),+oo);
normreference(R,S,p,n)={
  my(z=Mod(x,polcyclo(p^n,x)),A=fourier(R,S,z),last=0,out=List());
  for(j=1,min(#R,#S),
    my(cost=+oo);
    forsubset([#R,j],rows, forsubset([#S,j],cols,
      cost=min(cost,normval(matdet(vecextract(A,rows,cols)),p))));
    listput(out,if(cost==+oo,+oo,cost-last)); last=cost);
  Vec(out);
}
\\ D2, independently using only rational rank and integer lattice indices.
latticefibres(R,S,p,n)={
  my(k=#R, M=p^n, e=eulerphi(M), P=polcyclo(M,x), z=Mod(x,P));
  if(!k,return([]));
  my(C=matrix(e,e,i,j,polcoef(lift(z^j),i-1)), powers=vector(M,i,C^(i-1)));
  my(B=matrix(e*k,e*k,i,j,
    powers[1+(R[(i-1)\e+1]*S[(j-1)\e+1])%M][(i-1)%e+1,(j-1)%e+1]));
  my(free=k-matrank(B)/e, oldcount=k, oldlength=0, step=0);
  my(Pi=matid(e)-C, power=matid(e),out=List());
  while(oldcount>free,
    step++; power=power*Pi;
    my(D=matrix(e*k,e*k,i,j,if((i-1)\e==(j-1)\e,power[(i-1)%e+1,(j-1)%e+1],0)));
    my(H=mathnf(matconcat([B,D])),length=sum(i=1,e*k,valuation(H[i,i],p)));
    my(count=length-oldlength);
    for(j=1,oldcount-count,listput(out,step-1));
    oldcount=count; oldlength=length);
  for(j=1,free,listput(out,+oo));
  Vec(out);
}
sameclass(a,b,p)=localintegral(a/b,p)&&localintegral(b/a,p);
compare(R,S,p)={
  my(a=prefixform(R,S,p),b=allideals(R,S,p),U=ordered(R,p),V=ordered(S,p),last=1);
  if(a[1]!=b[1] || #a[2]!=#b[2],error("ideal mismatch ",[R,S,p,a,b]));
  for(j=1,#a[2],
    my(prefix=tableminor(U[1..j],V[1..j]));
    if(!sameclass(a[2][j],b[2][j],p) || !sameclass(a[2][j],prefix/last,p),
      error("factor mismatch ",[R,S,p,j]));
    last=prefix);
  a;
}
runchecks()={
  my(ok=0,fail=0,layers=0,zeros=0,latticecases=0);
  forprime(p=2,5, for(k=1,4,
    forsubset([6,k],u, forsubset([6,k],v,
      my(R=Vec(u),S=Vec(v),a=compare(R,S,p));
      if(a[1],fail++,ok++)))));
  my(cases=[[[0,1,3],[0,1,3],3],[[0,1,3,6],[0,1,3,4],3],
    [[0,1,2,3,4],[0,2,4,1,9],2],[[-3,-3,1,5],[2,2,0,4],2],
    [[-4,-2,7,10],[-3,1,1,1],3],[[1,1,1],[0,2,4],5],[[],[],3],
    [[0,1,3,4,8],[0,1,2,5,8],2],[[0,1,7,4,8],[0,1,2,5,8],2]]);
  for(i=1,#cases,
    my(c=cases[i],a=compare(c[1],c[2],c[3]));
    if(a[1],fail++,ok++);
    if(i>=8,
      if(a[1]!=if(i==8,0,4),error("tree witness mismatch ",[i,a]));
      print("isometric example c=",c[1][3],", failed order=",a[1]));
    for(n=1,3,
      my(v=fibres(c[1],c[2],c[3],n),w=normreference(c[1],c[2],c[3],n));
      if(v!=w,error("norm mismatch ",[i,n,v,w]));
      if(n<=2 || (i==2 && n==3),
        my(zv=latticefibres(c[1],c[2],c[3],n));
        if(zv!=v,error("lattice mismatch ",[i,n,zv,v])); latticecases++);
      if(!a[1],
        my(z=Mod(x,polcyclo(c[3]^n,x)),pred=vector(#v,j,if(j>#a[2],+oo,normval(subst(a[2][j],x,z),c[3]))));
        if(v!=pred,error("base change mismatch ",[i,n,pred,v])));
      layers++; if(#v && v[#v]==+oo,zeros++);
      if(i==2,print("obstruction fibre n=",n," ",v))));
  forprime(p=2,3,for(n=1,2,
    for(k=1,3,forsubset([5,k],u,forsubset([5,k],v,
      my(a=fibres(Vec(u),Vec(v),p,n),b=normreference(Vec(u),Vec(v),p,n));
      if(a!=b,error("fibre mismatch ",[u,v,p,n]));
      layers++; if(a[k]==+oo,zeros++))))));
  print("prefix vs all ideals: Smith=",ok,", fail=",fail);
  print("fibre vs norm: cases=",layers,", singular=",zeros);
  print("integer lattice vs fibre: ",latticecases);
  my(trials=0);
  forprime(p=2,5,for(k=1,7,
    my(A=matrix(k,k,i,j,Mod(1,p)*(1+x)^((i-1)*(j-1))),d=matsnf(A));
    my(obs=vector(k,i,valuation(d[k+1-i],x)));
    my(pred=vector(k,i,sum(j=1,i-1,p^valuation(j,p))));
    if(obs!=pred,error("continuous alphabet mismatch ",[p,k,obs,pred]));
    trials++));
  print("finite characteristic continuous alphabets: ",trials);
}
iferr(runchecks(),err,print(err);quit(1));
