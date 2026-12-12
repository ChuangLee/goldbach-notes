// L17: Z[sqrt2] binary Goldbach, second independent implementation (no FFT, no box):
// enumerate reduced orbit representatives alpha=a+b*sqrt2 (a>0, -a/2<b<=a/2, norm n=a^2-2b^2<=X)
// of the action of totally positive units eps^2=3+2sqrt2, and count ordered pairs
// (beta, alpha-beta) of totally positive prime elements by direct enumeration of beta.
// usage: ./orbits X [dumpfile]
#include <stdio.h>
#include <stdlib.h>
#include <math.h>
typedef long long ll;
static unsigned char *pr; static ll X;
static inline int isprime_elt(ll c, ll d){ // assumes c>0, c*c>2*d*d
    ll n=c*c-2*d*d;
    if(pr[n] && n!=2) return 1;               // n=2 (ramified) or split prime
    ll r=(ll)llround(sqrt((double)n));
    if(r*r==n && pr[r] && (r%8==3||r%8==5) && c%r==0 && d%r==0) return 1; // inert p times unit
    return 0;
}
static ll isq(ll x){ if(x<0) return -1; ll r=(ll)sqrt((double)x); while(r*r>x) r--; while((r+1)*(r+1)<=x) r++; return r; }
static ll rep(ll a, ll b){
    ll r=0;
    for(ll c=1;c<a;c++){
        ll m1=isq((c*c-1)/2), m2=isq(((a-c)*(a-c)-1)/2);
        ll lo=-m1, hi=m1; if(b-m2>lo) lo=b-m2; if(b+m2<hi) hi=b+m2;
        for(ll d=lo; d<=hi; d++) if(isprime_elt(c,d) && isprime_elt(a-c,b-d)) r++;
    }
    return r;
}
int main(int argc,char**argv){
    X=atoll(argv[1]); FILE*df=argc>2?fopen(argv[2],"w"):NULL;
    pr=malloc(X+2); for(ll i=0;i<=X;i++) pr[i]=1; pr[0]=pr[1]=0;
    for(ll i=2;i*i<=X;i++) if(pr[i]) for(ll j=i*i;j<=X;j+=i) pr[j]=0;
    ll amax=isq(2*X);
    ll cnt[2]={0,0}, exc[2]={0,0}, maxexc[2]={0,0};
    // per dyadic norm range: min r and min of r*log^2(n)/n, even a only
    double minratio[40]; ll minr[40]; for(int i=0;i<40;i++){minratio[i]=1e300;minr[i]=-1;}
    for(ll a=1;a<=amax;a++){
        for(ll b=-((a-1)/2); 2*b<=a; b++){
            ll n=a*a-2*b*b; if(n>X) continue;
            ll r=rep(a,b); int par=a&1;
            cnt[par]++;
            if(r==0){ exc[par]++; if(n>maxexc[par]) maxexc[par]=n;
                if(!par) printf("EXC even-a: norm %lld  alpha=(%lld,%lld)\n",n,a,b); }
            if(!par){ int k=0; while((1LL<<(k+1))<=n) k++;
                if(minr[k]<0||r<minr[k]) minr[k]=r;
                if(n>20){ double q=r*log((double)n)*log((double)n)/n; if(q<minratio[k]) minratio[k]=q; } }
            if(df) fprintf(df,"%lld %lld %lld %lld\n",n,a,b,r);
        }
    }
    printf("X=%lld  orbits: a even %lld (exceptions %lld, max exceptional norm %lld); a odd %lld (exceptions %lld, max exceptional norm %lld)\n",
        X,cnt[0],exc[0],maxexc[0],cnt[1],exc[1],maxexc[1]);
    for(int k=1;k<40;k++) if(minr[k]>=0) printf("norm in [2^%d,2^%d): min r = %lld, min r*log^2(n)/n = %.4f\n",k,k+1,minr[k],minratio[k]>1e299?0.0:minratio[k]);
    return 0;
}
