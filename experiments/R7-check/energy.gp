audit_energy(n) = {
  my(group = znstar(n, 1), ord = group.cyc[1]);
  my(root = Mod('t, polcyclo(ord, 't)));
  my(roots = vector(ord, j, root^(j-1)));
  my(window = select(p -> n % p != 0, primes([ceil(n/3), floor(2*n/3)])));
  my(pairs = #select(p -> 2*p < n && isprime(n-p), window));
  my(energy = 0);
  for(c = 1, n-1,
    if(gcd(c,n) != 1, next);
    my(chi = znconreylog(group,c), a = 0, abar = 0);
    for(i = 1, #window,
      my(j = ord*chareval(group,chi,window[i]));
      a += roots[1+j];
      abar += roots[1+((-j) % ord)];
    );
    energy += roots[1+ord*chareval(group,chi,n-1)] * a * abar;
  );
  if(energy != 2*eulerphi(n)*pairs, error("energy mismatch at N=", n));
}

iferr(forstep(n = 8, 406, 2, audit_energy(n)), err, print(err); quit(1));
print("200 exact character sums in cyclotomic rings agree.");
