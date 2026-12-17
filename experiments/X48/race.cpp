// Fixed total, unchanged y, and y paired to the next x in its class (mod 210).
// Keep all 2x2 projected tables by residue. Order PP, PB, RP, RB.
#include "blocks.h"
#include <iostream>
using namespace std;
int main(){
    const Factors f;
    vector<uint16_t> A(B+210),Y(B),Z(210);
    I n;
    int t12,t8,t5,t4,u1,u2;
    while(cin>>n>>t12>>t8>>t5>>t4>>u1>>u2){
        assert(n>=64 && n<=6000000000ULL && n%2==0);
        I lo=n/3+1,hi=(2*n-1)/3;
        f.read(lo,min<I>(210,hi-lo+1),Z);
        // Only test a cofactor after the least prime meets the lower cutoff.
        int maxq=int(hi/(t5+1));
        vector<bool> composite(maxq+1,false);
        for(int p:f.primes){
            if(I(p)*p>I(maxq))break;
            for(int i=p*p;i<=maxq;i+=p)composite[i]=true;
        }
        I acc[3][210][8]={},pop[3][2]={};
        for(I a=lo;a<=hi;a+=B){
            int len=min<I>(B,hi-a+1);
            int extra=min<I>(210,hi-a+1-len);
            f.read(a,len+extra,A);
            f.read(n-(a+len-1),len,Y);
            for(int i=0;i<len;i++){
                int x=A[i], y=Y[len-i-1];
                if(y && (y<=t5 || composite[(n-a-i)/y]))continue;
                int r=i+210<len+extra ? A[i+210] : Z[(a+i-lo)%210];
                for(int q=0;q<3;q++){
                    if(y && q!=2 && (y<=t4 || y>(q ? u2:u1)))continue;
                    int cut=q==2?t8:t12;
                    int b=bool(y);
                    pop[q][b]++;
                    auto &v=acc[q][(a+i)%210];
                    if(!x || x>cut)v[2*bool(x)+b]++;
                    if(!r || r>cut)v[4+2*bool(r)+b]++;
                }
            }
        }
        cout<<n;
        for(int q=0;q<3;q++){
            for(I c:pop[q])cout<<' '<<c;
            for(auto &v:acc[q])for(I c:v)cout<<' '<<c;
        }
        cout<<'\n';
    }
}
