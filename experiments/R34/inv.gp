\\ R34: table of integer invariants from different domains for odd squarefree n
E1=ellinit([0,-1,1,-10,-20]); E2=ellinit([0,0,1,-1,0]);
{forstep(n=15,12001,2,
  if(!issquarefree(n), next);
  f=factor(n); om=#f[,1];
  car=lcm(apply(p->p-1,f[,1]~));
  v=[n,om,f[1,1],qfbclassno(if(n%4==3,-n,-4*n)),qfbclassno(if(n%4==1,n,4*n)),eulerphi(n),sigma(n),numbpart(n)%16,ramanujantau(n)%16,ellak(E1,n)%16,ellak(E2,n)%16,znorder(Mod(2,n)),car,sigma(n,3)%16,fibonacci(n)%n,binomial(2*n,n)%16,numdiv(n*(n+1))%16];
  print(strjoin(apply(x->Str(x),v)," "));
)}
quit
