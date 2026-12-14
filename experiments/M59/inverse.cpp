// Reverse search. N=(3u-11)/2; two labels q|u,p|(u-6). No source table needed.
#include <algorithm>
#include <array>
#include <cassert>
#include <cstdint>
#include <iostream>
#include <numeric>
#include <vector>
using namespace std;
using Z=int64_t;
constexpr int R=5,D=49;
struct Limit { int reach=0,unit=0; };
struct Channel {
    Limit table[D+1][4*D]={};
    explicit Channel(int t){
        for(int e=2;e<=D;e++) if(e!=3)
            for(int w=1;w<4*e;w+=2)for(int c=1;c<e;c++)if(gcd(c,e)==1){
                auto& L=table[e][w];
                int k=(2*e-3*w*c)%(4*e);
                if(k<0)k+=4*e;
                if(!k && abs(c*t)<=2*e*R)L.reach=100000;
                for(int b:{k,k-4*e})if(b){
                    int q=(2*e*R-(b>0?1:-1)*c*t)/abs(b);
                    L.reach=max(L.reach,q);
                    if(abs(b)==1)L.unit=max(L.unit,q);
                }
            }
    }
    int jump(int q,Z w)const{
        // Any earlier contact rules out a first hit above 31. Probe dense levels first.
        for(int e:{31,29,28,25,26,23,22,27,24,30})if(q<=table[e][w%(4*e)].reach)return 0;
        for(int e=2;e<=21;e++)if(q<=table[e][w%(4*e)].reach)return 0;
        for(int e=32;e<=D;e++){
            auto L=table[e][w%(4*e)];
            if(q<=L.reach)return q<=L.unit || L.reach==100000 ? 0 : e;
        }
        return 0;
    }
};
bool prime(int n){
    for(int k=2;k*k<=n;k++)if(n%k==0)return false;
    return n>=2;
}
#ifndef REFLECT
int main(int argc,char** argv){
    Z ceiling=argc==1?10000000000LL:stoll(argv[1]);
    assert(10000000<=ceiling && ceiling<=10000000000000LL);
    const Channel left(11),right(-7);
    int progressions=0;
    Z popped=0,eligible=0;
    // Restrict both labels to the support of a nonunit hit, q>3D.
    for(int p=3*D+1;p<=17*D/2;p++)if(prime(p))
    for(int q=3*D+1;q<=21*D/2;q++)if(prime(q) && p!=q){
        // u=1 mod 12, u=0 mod q, u=6 mod p.
        Z u=1;
        while(u%q)u+=12;
        while((u-6)%p)u+=12*q;
        Z step=12*q*p;
        while(u<1000000)u+=step;
        ++progressions;
        Z r=u/q,s=(u-6)/p;
        for(;3*u<=2*ceiling+11;u+=step,r+=12*p,s+=12*q){
            ++popped;
            int E=left.jump(q,r);
            if(!E)continue;
            int F=right.jump(p,s);
            if(!F)continue;
            // Keep the full set of source rows 31-rough. Other factors are checked in Python.
            bool ok=true;
            for(int f:{5,7,11,13,17,19,23,29,31}){
                int j=u%f;
                if(!j || j==6%f || j==11%f || j==f-1){ok=false;break;}
            }
            if(!ok)continue;
            ++eligible;
            cout<<"["<<(3*u-11)/2<<","<<u<<","<<q<<","<<p<<","<<E<<","<<F<<"]\n";
        }
    }
    cerr<<"{\"ceiling\":"<<ceiling<<",\"progressions\":"<<progressions<<",\"examined\":"<<popped
        <<",\"candidates\":"<<eligible<<"}\n";
}
#endif
