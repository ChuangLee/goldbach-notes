\\ R70 对角过剩 eps_D(A) = log [ ⊕ e^{Λ(a)} Z : L_A^{(D)} ],  L_A^{(D)} = 列格 of [C(a,i)]_{a in A, 1<=i<=D}.  内存 <200MB
lam(a)= my(f=factor(a)); if(matsize(f)[1]==1, f[1,1], 1);
idx(A,D)= my(K=#A, M=matrix(K,D,j,i,binomial(A[j],i)), s=matsnf(M), g=1); for(k=1,#s, if(s[k]!=0, g*=s[k])); g/prod(j=1,K,lam(A[j]));
gset(N)= my(X=N\2, S=List()); forprime(p=3,N-3, my(a=if(p>X,p,N-p)); if(a>X, listput(S,a))); Set(Vec(S));
{
print("# density sweep, A random in (X,2X], D=X");
X=80; forstep(K=10,80,10, my(A=vecsort(vector(K,i,0)), T=numtoperm(X,random(X!))); A=vecsort(vector(K,i,X+T[i])); my(e=idx(A,X)); print("dens ",K,"/",X," eps=",precision(log(e)*1.,9)," idx=",factor(e)));
print("# Goldbach sets A_N = P∩(X,N) ∪ (N-P∩[3,X)), sweep D from K to X");
foreach([120,122,126,128,210,212,240,242], N, my(A=gset(N), K=#A, X=N\2, r=sum(p=3,X, isprime(p)&&isprime(N-p)));
  print("N=",N," K=",K," r=",r);
  forstep(D=K,X,max(1,(X-K)\6), my(e=idx(A,D)); print("  D=",D," eps=",precision(log(e)*1.,9)," ",if(e<10^30,factor(e),"big")));
);
}
