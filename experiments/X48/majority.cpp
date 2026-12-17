// x runs through the whole middle third; also tabulate the disjoint edges x<y.
#include "blocks.h"
#include <iostream>
using namespace std;
int main(){
    Factors primes;
    vector<uint16_t> A(B+210),Y(B),Z(210);
    I n;
    int t[4];
    while(cin>>n>>t[0]>>t[1]>>t[2]>>t[3]){
        assert(n>=64 && n<=6000000000ULL && n%2==0);
        I lo=n/3+1,hi=(2*n-1)/3;
        primes.read(lo,min<I>(210,hi-lo+1),Z);
        I pop[4][2]={},v[4][8]={};
        I same[4][210][2]={};
        for(I a=lo;a<=hi;a+=B){
            int len=min<I>(B,hi-a+1);
            int extra=min<I>(210,hi-a+1-len);
            primes.read(a,len+extra,A);
            primes.read(n-(a+len-1),len,Y);
            for(int i=0;i<len;i++){
                int x=A[i], y=Y[len-i-1];
                int z=i+210<len+extra ? A[i+210] : Z[(a+i-lo)%210];
                if(y && y<=t[3])continue;
                for(int q=0;q<4;q++){
                    if(y && y<=t[q])continue;
                    pop[q][bool(y)]++;
                    if(!x || x>t[q]){
                        v[q][2*bool(x)+bool(y)]++;
                        if(2*(a+i)<n && bool(x)==bool(y))
                            same[q][(a+i)%210][bool(y)]++;
                    }
                    if(!z || z>t[q])v[q][4+2*bool(z)+bool(y)]++;
                }
            }
        }
        cout<<n;
        for(int q=0;q<4;q++){
            for(I b:pop[q])cout<<' '<<b;
            for(I b:v[q])cout<<' '<<b;
            I moved=0,off=0,old=0;
            for(auto &w:same[q]){
                old+=min(w[0],w[1]/2);
                moved+=min(w[0],w[1]);
                off+=w[0];
            }
            cout<<' '<<moved<<' '<<off<<' '<<old;
        }
        cout<<'\n';
    }
}
