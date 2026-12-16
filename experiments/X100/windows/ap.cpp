// Sieve |a+q*t| on an interval specified by its first positive value n.
// Keep exactly products of distinct eligible primes. All input numbers fit u128.
#include <algorithm>
#include <cassert>
#include <cstdint>
#include <iostream>
#include <limits>
#include <string>
#include <vector>
using namespace std;
using U=__uint128_t;
using u64=uint64_t;
using u32=uint32_t;
static constexpr U MAX=~U(0);
U parse(const string& z) {
    U x=0;
    for(char c:z) {
        assert('0'<=c && c<='9' && x<=(MAX-(c-'0'))/10);
        x=x*10+c-'0';
    }
    return x;
}
u32 inverse(u64 x,u32 p) {
    u64 y=1;
    for (u32 r=p-2;r;r>>=1) {
        if(r&1) y=y*x%p;
        x=x*x%p;
    }
    return y;
}
vector<u32> primes(u32 b) {
    vector<bool> composite(b+1);
    vector<u32> ans;
    for(u32 p=2;p<=b;p++)if(!composite[p]) {
        if (u64(p)*p>b) ans.push_back(p);
        if (u64(p)*p<=b) for(u32 i=p*p;i<=b;i+=p)composite[i]=true;
    }
    return ans;
}
int main(){
    ios::sync_with_stdio(false);
    string start,step,ban;
    u32 B,len;
    u32 lastB=0;
    vector<u32> ps;
    while(cin>>start>>step>>B>>ban>>len) {
        U n=parse(start),q=parse(step),K=parse(ban);
        assert(n>0 && q>0 && B>1 && B<=(1u<<24) && K>0 &&
               len>=1 && len<=(1u<<28) && q<=(MAX-n)/len);
        if(B!=lastB){ps=primes(B);lastB=B;}
        vector<u32> p,r;
        for(u32 l:ps) {
            if(K%l==0) continue;
            u32 a=n%l,b=q%l;
            if(!b&&a) continue;
            p.push_back(l);
            r.push_back(b?u64(l-a)*inverse(b,l)%l:B+1);
        }
        const u32 chunk=1<<17;
        vector<U> rest(chunk);
        u32 hits=0;
        for(u32 t=0;t<len;t+=chunk) {
            u32 w=min(chunk,len-t);
            for(u32 j=0;j<w;j++)rest[j]=n+q*(t+j);
            for(size_t z=0;z<p.size();z++) {
                u32 l=p[z],s=r[z];
                // For a prime dividing the full progression, divide once at every index.
                u32 j=s<=B?(s+l-(t%l))%l:0, stride=s<=B?l:1;
                for(;j<w;j+=stride) {
                    U v=rest[j];
                    if(v<=numeric_limits<u64>::max()) rest[j]=(u64)v/l;
                    else rest[j]=v/l;
                }
            }
            for(u32 j=0;j<w;j++)if(rest[j]==1) {
                if(hits++) cout<<' ';
                cout<<t+j;
            }
        }
        cout<<'\n'<<flush;
    }
}
