\\ R31 feature screen: intrinsic non-character readings of n vs Omega(n) on rough n (lpf>100)
A=10^6; B=A+4*10^5; N0=2*10^6+2;
ds(n,b)=vecsum(digits(n,b));
{forstep(n=A+1,B,2,
  f=factor(n); if(f[1,1]<=100, next);
  om=vecsum(f[,2]);
  if(!issquarefree(n), next);
  h=qfbclassno(if(n%4==3,-n,-4*n));
  u=norm(quadunit(4*n));
  hr=qfbclassno(4*n);
  ln=#contfrac(N0/n);
  print(n" "om" "n%8" "valuation(h,2)" "u" "valuation(hr,2)" "ds(n,2)%2" "ds(n,3)%2" "ds(n,10)%2" "ln%2" "kronecker(n,N0-1)" "h" "hr);
)}
quit
