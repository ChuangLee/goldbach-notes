// L17(c): rational even N viewed in Z[sqrt2]. W_K(N) = ordered pairs of totally positive primes pi1+pi2=N.
// Galois sigma: d -> -d acts on W_K(N); fixed points = rational witnesses (both primes inert, = +-3 mod 8).
// Unordered pairs fixed by sigma: rational pairs, or conjugate pairs {pi, pi'} with pi = N/2 + d sqrt2 (d>0).
// Checks:  u_K(N) == u_Zinert(N) + T(N)  (mod 2); prints sizes. usage: ./descent Nmax
#include <stdio.h>
#include <stdlib.h>
#include <math.h>
typedef long long ll;
static unsigned char *pr;
static ll isq(ll x){ if(x<0) return -1; ll r=(ll)sqrt((double)x); while(r*r>x) r--; while((r+1)*(r+1)<=x) r++; return r; }
static inline int ipe(ll c, ll d){ ll n=c*c-2*d*d; if(pr[n]) return 1; ll r=isq(n);
    if(r*r==n && pr[r] && (r%8==3||r%8==5) && c%r==0 && d%r==0) return 1; return 0; }
int main(int argc,char**argv){
    ll M=atoll(argv[1]), X=M*M;
    pr=malloc(X+2); for(ll i=0;i<=X;i++) pr[i]=1; pr[0]=pr[1]=0;
    for(ll i=2;i*i<=X;i++) if(pr[i]) for(ll j=i*i;j<=X;j+=i) pr[j]=0;
    ll viol=0, zero_rat=0, zero_rat_not4=0, oddu=0, tot=0, zeroK=0;
    printf("# N  r_K(ordered)  rational(ordered, d=0)  T(conj pairs)  u_K  u_Zinert  r_Z(all primes, ordered)\n");
    for(ll N=4;N<=M;N+=2){
        ll r=0, rat=0, T=0, rz=0;
        for(ll c=1;c<N;c++){
            if(pr[c]&&pr[N-c]) rz++;
            ll m1=isq((c*c-1)/2), m2=isq(((N-c)*(N-c)-1)/2), m=m1<m2?m1:m2;
            for(ll d=-m;d<=m;d++) if(ipe(c,d)&&ipe(N-c,-d)){ r++; if(d==0) rat++; if(2*c==N && d>0) T++; }
        }
        int half = (N%2==0 && ipe(N/2,0)) ? 1:0;          // pi1=pi2=N/2
        ll uK=(r+half)/2, uZ=(rat+half)/2;
        if(((uK-uZ-T)&1)!=0) viol++;
        tot++; if(r==0) zeroK++; if(rat==0){ zero_rat++; if(N%8!=4) zero_rat_not4++; } if(uK&1) oddu++;
        if(N<=40 || N%500==0 || N==M) printf("%lld %lld %lld %lld %lld %lld %lld\n",N,r,rat,T,uK,uZ,rz);
    }
    printf("N even in [4,%lld]: %lld values; r_K=0: %lld; parity identity violations: %lld; no rational (inert-inert) witness: %lld (of which N!=4 mod 8: %lld); u_K odd: %lld\n",M,tot,zeroK,viol,zero_rat,zero_rat_not4,oddu);
    return 0;
}
