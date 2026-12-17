// Coordinates P,H,S,O. Only the analytic check of the S row needs H or P.
// Also count unordered edges for swapping a common vector inside each class.
#include "blocks.h"
#include <iostream>
using namespace std;
int main(int argc,char **){
    bool swap_s=(argc==2);
    Factors factors;
    vector<uint16_t> X(B+210),Y(B),first(210);
    I n;
    int low,high;
    while(cin>>n>>low>>high){
        assert(n>=64 && n<=6000000000ULL && n%2==0 && 0<low && low<=high);
        I lo=n/3+1,hi=(2*n-1)/3;
        factors.read(lo,min<I>(210,hi-lo+1),first);
        I tab[2][4][4]={},pool[210][4]={};
        auto tag=[&](int f){return !f?0:f>high?1:f>low?2:3;};
        for(I a=lo;a<=hi;a+=B){
            int len=min<I>(B,hi-a+1),ex=min<I>(210,hi-a+1-len);
            factors.read(a,len+ex,X);
            factors.read(n-(a+len-1),len,Y);
            for(int i=0;i<len;i++){
                int x=tag(X[i]),y=tag(Y[len-i-1]);
                int r=tag(i+210<len+ex?X[i+210]:first[(a+i-lo)%210]);
                tab[0][y][x]++;
                tab[1][y][r]++;
                auto &v=pool[(a+i)%210];
                if(2*(a+i)<n && x==y && x<2)v[x]++;
                if(x==1 && y==3)v[2]++;
                if(swap_s && 2*(a+i)<n && x==y && x==2)v[3]++;
            }
        }
        cout<<n;
        for(auto &m:tab)for(auto &r:m)for(auto z:r)cout<<' '<<z;
        I in=0,out=0,ss=0;
        for(auto &v:pool){
            in+=min(v[0],v[1]);
            ss+=min(v[0],v[3]);
            out+=min(v[0]-min(v[0],v[1]),v[2]);
        }
        cout<<' '<<in<<' '<<out;
        if(swap_s)cout<<' '<<ss;
        cout<<'\n';
    }
}
