\\ R32: integer discriminant screen. f_{n,k} = digit polynomial of n in base k (standard and balanced digits).
\\ function-field Pellet: mu(f mod k) = (-1)^(deg f) * (disc f / k) * (sign conv). Does (disc f_{n,k}/k) follow lambda(n)?
bal(n,k)={my(v=List(),r); while(n!=0, r=n%k; if(r>k\2, r-=k); listput(v,r); n=(n-r)/k); Polrev(Vec(v))};
K=[3,7,11,19,23,43,5,13,101,103];
{forstep(n=10^6+1,10^6+3*10^5,2,
  f=factor(n); if(f[1,1]<=100 || !issquarefree(n), next);
  om=vecsum(f[,2]);
  s=concat([n,om,n%4]);
  for(i=1,#K, k=K[i];
    P=Pol(digits(n,k)); Q=bal(n,k);
    s=concat(s,[kronecker(poldisc(P),k)*(-1)^poldegree(P), kronecker(poldisc(Q),k)*(-1)^poldegree(Q), moebius(1)*if(issquarefree(Mod(P,k)),(-1)^(#factormod(P,k)[,1]),0)]));
  print(strjoin(apply(x->Str(x),s)," "));
)}
quit
