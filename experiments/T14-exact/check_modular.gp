\\ From the repository root: gp -fq experiments/T14-exact/check_modular.gp
\\ D on the polynomial ring Q[E2,E4,E6] in normalized Eisenstein series.
ramanujan(polynomial) = {
  deriv(polynomial, e2) * (e2^2-e4)/12 +
  deriv(polynomial, e4) * (e2*e4-e6)/3 +
  deriv(polynomial, e6) * (e2*e6-e4^2)/2
};

apply_derivatives(coefficients, series) = {
  my(term=series, result=0);
  for(j=1, #coefficients,
    result += coefficients[j]*term;
    term = ramanujan(term)
  );
  result
};

s1=(1-e2)/24;
s3=(e4-1)/240;
s5=(1-e6)/504;
s7=(e4^2-1)/480;
discriminant=(e4^3-e6^2)/1728;
detector=apply_derivatives([1,-1,1],s1)-s3;
poly1=[77,-497,497,-350,70,-14];
poly3=[273,-140,238,-56,15];
poly5=[-147,49,-21];
rhs=apply_derivatives(poly1,s1)+apply_derivatives(poly3,s3)+apply_derivatives(poly5,s5)+7*s7-discriminant;
limit=1000;
h=vector(limit,n,(n^2-n+1)*sigma(n)-sigma(n,3));
at(coefficients,n)=sum(j=1,#coefficients,coefficients[j]*n^(j-1));
r2(n)=4*sumdiv(n,d,kronecker(-4,d));
classbit(n)=if(n%4==3 && issquarefree(n),3*qfbhclassno(n),0);
thetabit(n)=if(n>1 && n%4==1 && issquarefree(n),r2(n)/8,0);
verify_all() = {
  my(tauval=vector(limit));
  if(840*detector^2 != rhs, error("symbolic h*h identity"));
  print("Exact polynomial identity for 840 h*h verified.");
  tauval[1]=1;
  for(n=2,limit,
    tauval[n]=-24*sum(j=1,n-1,sigma(j)*tauval[n-j])/(n-1);
    if((h[n]==0)!=isprime(n) || h[n]!=sumdiv(n,d,d*(d^2-1)*((n/d)^2-1)), error("h detector at ",n));
    if((classbit(n)+thetabit(n))%2 != (n%2 && isprime(n)), error("class/theta bit at ",n));
    if(120*sum(a=1,n-1,sigma(a,3)*sigma(n-a,3))!=sigma(n,7)-sigma(n,3),error("sigma3 convolution, ",n));
    if(840*sum(a=1,n-1,h[a]*h[n-a])!=at(poly1,n)*sigma(n)+at(poly3,n)*sigma(n,3)+at(poly5,n)*sigma(n,5)+7*sigma(n,7)-tauval[n],error("h convolution at ",n));
    if(n%2==0,
      my(m=n/2, odd_conv=sum(j=0,m-1,sigma(2*j+1)*sigma(n-2*j-1)));
      if(odd_conv!=sigma(m,3)-if(m%2==0,sigma(m/2,3),0),error("odd convolution at ",n))
    );
    if(n>=8 && n%4==0,
      my(g=sum(a=2,n/2,isprime(a)*isprime(n-a)));
      if(sum(a=3,n-3,thetabit(a)*classbit(n-a))%2 != g%2,error("mixed residues, ",n))
    )
  )
};
iferr(verify_all(), err, print(err); quit(1));
print("Direct coefficients, prime indicators and mixed Goldbach parity checked through ",limit,".");
quit(0);
