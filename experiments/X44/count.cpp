// Exact counts for the odd addresses 2*i+1. Each count is < B < 998244353.
// stdin: B and h, then h vectors of B/2 bytes, then a list of ordered pairs.
// stdout: B/4 uint32 coefficients per pair, N = B/2+2, B/2+4, ..., B.
#include <cassert>
#include <cstdint>
#include <iostream>
#include <vector>
using u = std::uint32_t;
using row = std::vector<u>;
constexpr u mod = 998244353;
u mul(u x,u y) { return std::uint64_t(x)*y%mod; }
u power(u x,u n) {
    u y=1;
    while(n) { if(n&1)y=mul(y,x); x=mul(x,x); n>>=1; }
    return y;
}
void transform(row& a,bool inv) {
    const u n=a.size();
    for(u i=1,j=0;i<n;++i) {
        u bit=n>>1;
        for(;j&bit;bit>>=1) j^=bit;
        j^=bit;
        if(i<j)std::swap(a[i],a[j]);
    }
    for(u len=2;len<=n;len<<=1) {
        u w=power(3,(mod-1)/len);
        if(inv) w=power(w,mod-2);
        for(u i=0;i<n;i+=len) {
            u r=1;
            for(u j=i;j<i+len/2;++j) {
                u x=a[j], y=mul(a[j+len/2],r);
                a[j]=(x+y>=mod?x+y-mod:x+y);
                a[j+len/2]=(x>=y?x-y:x+mod-y);
                r=mul(r,w);
            }
        }
    }
    if(inv) {
        const u f=power(n,mod-2);
        for(auto &x:a)x=mul(x,f);
    }
}
u read_word() {
    u x;
    std::cin.read(reinterpret_cast<char*>(&x),sizeof(x));
    assert(std::cin);
    return x;
}
int main() {
    std::ios::sync_with_stdio(false);
    const u B=read_word(),h=read_word();
    assert(B>=16 && B<=1u<<23 && (B&(B-1))==0 && (mod-1)%B==0 && h<=64);
    row c(B);
    std::vector<row> f(h,row(B));
    for(auto &a:f) {
        std::vector<unsigned char> data(B/2);
        std::cin.read(reinterpret_cast<char*>(data.data()),B/2);
        assert(std::cin);
        for(u j=0;j<B/2;++j) { assert(data[j]<=1); a[j]=data[j]; }
        transform(a,false);
    }
    for(u k=read_word();k;k--) {
        u i=read_word(),j=read_word();
        assert(i<h && j<h);
        for(u t=0;t<B;++t)c[t]=mul(f[i][t],f[j][t]);
        transform(c,true);
        for(u t=B/4;t<B/2;++t) assert(c[t]<=B/2);
        std::cout.write(reinterpret_cast<char*>(c.data()+B/4),sizeof(u)*B/4);
    }
}
