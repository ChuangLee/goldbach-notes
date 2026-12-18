\\ R45: is the prime polynomial P_N(z) = sum_{p<=N} z^(p-2) irreducible over Q?  If yes, the only 0/1 set with the same
\\ difference multiset (same Fourier magnitudes) as the primes up to N is the reflection: differences determine sums.
\\ RUN: tools/run-limited.sh -m 2 gp -q experiments/R45/homometric.gp
{
  my(res=List());
  forstep(N=50, 3000, 59,
    my(P=0); forprime(p=2,N, P+=x^(p-2));
    my(f=factor(P), k=matsize(f)[1], dg=vector(k,i,poldegree(f[i,1])));
    listput(res,[N, primepi(N), poldegree(P), k, vecmax(dg)]);
    print(N," pi=",primepi(N)," deg=",poldegree(P)," factors=",k," degs=",if(k<=4,dg,"many")));
  \\ odd primes only (shift by 3), and odd primes in the variable z^2 -> y
  forstep(N=101, 2001, 190,
    my(Q=0); forprime(p=3,N, Q+=x^((p-3)/2));
    my(f=factor(Q)); print("odd-half N=",N," deg=",poldegree(Q)," factors=",matsize(f)[1]," degs=",vector(matsize(f)[1],i,poldegree(f[i,1]))));
}
