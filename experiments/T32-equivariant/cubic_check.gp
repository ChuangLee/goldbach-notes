\\ Independent small-box check using PARI's signs and ideal factorization.
nf = nfinit(x^3+x^2-2*x-1);
th = Mod(x, nf.pol);
is_tp_prime(z) = {
  my(factors);
  if(z==0 || vecmin(nfeltsign(nf,z)) <= 0, return(0));
  factors = idealfactor(nf,z);
  return(matsize(factors)[1] == 1 && factors[1,2] == 1);
};
count_witnesses(n) = {
  my(total=0, z);
  for(b=-n,n, for(c=-n,n, for(a=-n,2*n,
    z = a+b*th+c*th^2;
    if(is_tp_prime(z) && is_tp_prime(n-z), total++)
  )));
  return(total);
};
print("N,r");
forstep(n=4,20,2, print(n,",",count_witnesses(n)));
