// Two passes through matching blocks. No prime table of size N.
// Memory below 16 MiB. N may exceed 2^32, while each central integer fits.
#include <vector>
#include <array>
#include <cstdint>
#include <iostream>
#include <algorithm>
#include <cassert>
using namespace std;
using I=uint64_t;
constexpr int B=1<<18;
struct Segment {
    vector<uint32_t> rem;
    vector<uint8_t> omega,rough;
    Segment():rem(B),omega(B),rough(B){}
    void sieve(I lo,int len,I cut,const vector<int>& primes,bool needOmega){
        fill_n(omega.begin(),len,0);
        fill_n(rough.begin(),len,1);
        if(needOmega)for(int i=0;i<len;i++)rem[i]=uint32_t(lo+i);
        for(I p:primes){
            if(p*p>=lo+len)break;
            int i=(p-lo%p)%p,step=int(p);
            if (p<=cut) {
                for(;i<len;i+=step) rough[i]=0;
            } else if(needOmega) {
                uint32_t q=step;
                for(;i<len;i+=step) if(rough[i]){
                    do{rem[i]/=q;omega[i]++;}while(rem[i]%q==0);
                }
            } else {
                for(;i<len;i+=step)omega[i]=1;
            }
        }
        if(needOmega)for(int i=0;i<len;i++) omega[i]+=rem[i]>1;
    }
};
int main(){
    vector<int> primes;
    vector<char> notprime(65536);
    for(int p=2;p<65536;p++) if(!notprime[p]){
        primes.push_back(p);
        if(p<=255)for(int j=p*p;j<65536;j+=p)notprime[j]=1;
    }
    I n,xcut,ycut;
    Segment x,y;
    while(cin>>n>>xcut>>ycut) {
        assert(n>1000 && n<=6000000000ULL && n%2==0);
        I counts[2][4]={};
        I hi=(2*n-1)/3;
        for(I lo=n/3+1;lo<=hi;lo+=B){
            int len=min<I>(B,hi-lo+1);
            y.sieve(lo,len,ycut,primes,true);
            x.sieve(n-(lo+len-1),len,xcut,primes,false);
            for(int i=0;i<len;i++) if(y.rough[i]){
                int o=y.omega[i],j=len-1-i;
                assert(1<=o && o<=4);
                counts[0][o-1]++;
                if(x.rough[j] && x.omega[j])counts[1][o-1]++;
            }
        }
        cout<<n;
        for(auto &row:counts)for(I z:row)cout<<' '<<z;
        cout<<endl;
    }
}
