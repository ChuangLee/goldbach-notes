// Enumerate distinct allowed prime products once and fold the residues modulo 2q.
// A randomized control flips the lifted bit once per prime and reuses that bit.
#include <algorithm>
#include <array>
#include <cassert>
#include <cstdint>
#include <iostream>
#include <map>
#include <numeric>
#include <vector>
using namespace std;
using u64=uint64_t;
using i64=int64_t;
using u32=uint32_t;
using cell=array<int,4>;
u64 mix(u64 z) {
    z+=0x9e3779b97f4a7c15ULL;
    z=(z^(z>>30))*0xbf58476d1ce4e5b9ULL;
    z=(z^(z>>27))*0x94d049bb133111ebULL;
    return z^(z>>31);
}
struct experiment {
    u64 X;
    u32 B,d,lo,hi,m;
    vector<cell> a;
    vector<u32> p;
    vector<unsigned char> signs;
    array<u64,64> shape{};
    void enumerate(u64 n,size_t j,unsigned bits,u32 depth) {
        cell& c=a[n%m];
        ++c[0];++shape[depth];
        for(unsigned t=0;t<3;t++)c[t+1]+=(bits>>t)&1?-1:1;
        for(;j<p.size() && n*p[j]<=X;j++)enumerate(n*p[j],j+1,bits^signs[j],depth+1);
    }
    void run(u32 b,u32 x,u32 odd,u32 bottom,u32 top){
        assert(1<=b && b<29 && b+x<64 && odd%2 && 1<=bottom && bottom<=top && top<=22 && odd<=5);
        X=u64(1)<<x; B=u32(1)<<b; d=odd; lo=bottom; hi=top; m=d<<(hi+1);
        vector<bool> marked(B+1);
        for(u32 i=2;i<=B;i++)if(!marked[i]){
            if(u64(i)*i<=B){
                for(u32 v=i*i;v<=B;v+=i)marked[v]=true;
            } else if(i>2 && gcd(i,d)==1){
                p.push_back(i);signs.push_back(mix(i^0x42c941b288bLL)&7);
            }
        }
        a.resize(m,cell{});
        enumerate(1,0,0,0);
        cout<<"S";
        for(u64 r:shape)if(r)cout<<' '<<r;
        cout<<'\n';
        for(u32 q=m/2;q>=(d<<lo);q/=2){
            array<map<int,u64>,4> dist;
            array<int,4> peak{},arg{};
            int maxmass=0;
            for(u32 i=1;i<q;i+=2){
                if(gcd(i,d)>1)continue;
                cell& l=a[i];
                cell& h=a[i+q];
                for(int j=0;j<4;j++){
                    int u=abs(l[j]-h[j]);
                    dist[j][u]++;
                    if(u>peak[j]){peak[j]=u;arg[j]=i;}
                    if(j==0)assert(l[j]>=0 && h[j]>=0);
                    assert(i64(l[j])+h[j]<2147483647LL && i64(l[j])+h[j]>-2147483647LL);
                    l[j]+=h[j];
                }
                maxmass=max(maxmass,l[0]);
            }
            cout<<"Q "<<q<<' '<<maxmass<<'\n';
            for(int j=0;j<4;j++){
                int at=arg[j];
                cout<<"F "<<at<<' '<<a[at][0]-a[at+q][0]<<' '<<a[at+q][0];
                for(auto &v:dist[j])cout<<' '<<v.first<<' '<<v.second;
                cout<<'\n';
            }
        }
    }
};
int main(){
    ios::sync_with_stdio(false);
    u32 b,x,odd,lo,hi;
    while(cin>>b>>x>>odd>>lo>>hi) {
        experiment e;e.run(b,x,odd,lo,hi);
    }
}
