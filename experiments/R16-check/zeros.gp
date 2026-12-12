\\ Run using tools/run-limited.sh -m 1 gp -q experiments/R16-check/zeros.gp
default(realprecision, 38);

checkzeros(d, k, height) = {
  my(L, group, chi, odd = 0, deriv, energy, predicted, ordinates);
  my(arch, correction, partial, mass, residue);
  if(d == 1,
    L = lfuncreate(1),
    group = znstar(d, 1);
    chi = znconreychar(group, 2);
    L = lfuncreate([group, chi]);
    odd = (chareval(group, chi, -1) == 1/2);
    deriv = lfun(L, 1, 1) / lfun(L, 1)
  );
  arch = -log(Pi) + psi((1+odd)/2);
  correction = if(odd,
    -(k-1)/2 * log(1-1/k^2) + log(2*k/(k+1)),
    (k-1)*atanh(1/k) + log((k+1)/2)
  );
  if(k != 2, error("This check uses k=2, for which the short sum vanishes."));
  if(d == 1,
    energy = 2 + Euler - log(4*Pi);
    predicted = arch - correction + (k+1)*(1+Euler) + (1-k)*log(k),
    energy = log(d) + arch + 2*real(deriv);
    predicted = log(d) + arch - correction + k*deriv + conj(deriv)
  );
  ordinates = lfunzeros(L, [-height, height], 16);
  partial = sqrt(k)*sum(j=1,#ordinates, exp(I*log(k)*ordinates[j])/(1/4+ordinates[j]^2));
  mass = sum(j=1,#ordinates, 1/(1/4+ordinates[j]^2));
  residue = sqrt(k)*(energy - mass);
  if(abs(predicted-partial) > residue + 1e-25, error("outside the mass bound"));
  printf("%d\t%d\t%d\t%d\t%.9f\t%.9f\t%.9f\t%.9f\t%.9f\t%.9f\n",
    d, odd, height, #ordinates, real(predicted), imag(predicted),
    real(partial), imag(partial), abs(predicted-partial), residue);
};

print("d\todd\tT\tcount\tRe_formula\tIm_formula\tRe_zeros\tIm_zeros\tabs_diff\tmass_bound");
for(j=1,3,checkzeros([1,5,7][j], 2, 160));
quit;
