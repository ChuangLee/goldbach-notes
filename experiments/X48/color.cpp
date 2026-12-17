// Shifted Legendre symbols with zeros set to +1. Reads only the composite
// y's for the numerator. Also emits the uncolored denominator and a layer audit.
#include <algorithm>
#include <array>
#include <cassert>
#include <vector>
#include <iostream>
#include <cstdint>
using namespace std;

int main(){
    ios::sync_with_stdio(false);
    int top=0,n,cutX,cutY;
    vector<array<int,3>> tasks;
    while(cin>>n>>cutX>>cutY) {
        assert(64<=n && n<=100000000 && n%2==0);
        tasks.push_back({n,cutX,cutY});
        top=max(top,n);
    }
    vector<uint16_t> f(top+1);
    for (int p=2;p*p<=top;p++) if(!f[p])
        for(int j=p*p;j<=top;j+=p) if (!f[j]) f[j]=p;
    for(auto [N,xx,yy]:tasks){
        int lo=N/3+1,hi=(2*N-1)/3;
        vector<array<int,5>> rows;
        int counts[2][4]={};
        for(int y=lo;y<=hi;y++){
            if(f[y] && f[y]<=yy)continue;
            int x=N-y;
            int v=x+210<=hi?x+210:lo+(x-lo)%210;
            int mode=(f[x]>xx)+2*(f[v]>xx);
            if(!mode)continue;
            array<int,5> r{};
            r[0]=mode;
            int k=0;
            for(int w=y;w>1;){
                int q=f[w]?f[w]:w;
                k++;
                assert(k<=4 && q>yy);
                r[k]=q;
                w/=q;
            }
            for(int i=0;i<2;i++)if((mode>>i)&1)counts[i][k-1]++;
            if(k>=2) rows.push_back(r);
        }
        for(int p:{17,61,257,1021}){
            vector<int> signs(2*p,-1);
            for(int a=0;a<p;a++)signs[(a*a)%p]=1;
            for(int a=0;a<p;a++)signs[a+p]=signs[a];
            vector<int> freq[2];for(auto &v:freq)v.resize(p);
            int repeats[2]={};
            for(auto &r:rows){
                int m=r[0],q=r[1]%p,u=r[2]%p,v=r[3]%p,w=r[4]%p;
                bool rep=q==u || (r[3] && (v==q||v==u)) || (r[4] && (w==q||w==u||w==v));
                for(int i=0;i<2;i++) if ((m>>i)&1){
                    repeats[i]+=rep;
                    auto &a=freq[i];
                    // Two factors cancel. Three must all agree. Four split evenly.
                    if (!r[3]) {
                        for(int t=0;t<p;t++) a[t]+=signs[q+t]!=signs[u+t];
                    } else if (!r[4]) {
                        for(int t=0;t<p;t++) a[t]+=(signs[q+t]==signs[u+t] && signs[q+t]==signs[v+t]);
                    } else {
                        for(int t=0;t<p;t++) a[t]+=signs[q+t]+signs[u+t]+signs[v+t]+signs[w+t]==0;
                    }
                }
            }
            for(int i=0;i<2;i++){
                cout<<N<<' '<<p<<' '<<i;
                for(int b:counts[i])cout<<' '<<b;
                cout<<' '<<repeats[i];
                for(int b:freq[i])cout<<' '<<b;
                cout<<'\n';
            }
        }
    }
}
