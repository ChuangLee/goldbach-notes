// [B] Integer certificate. c++ -O3 -std=c++17 box_bound.cpp -o box_bound
#include <algorithm>
#include <array>
#include <cassert>
#include <cstdint>
#include <cstdlib>
#include <iostream>
#include <string>
#include <vector>
using i64=std::int64_t;
using big=__int128_t;
constexpr i64 M=1<<17, L=i64(1)<<42, S=i64(1)<<48;
struct Bracket { i64 l,r; };
static Bracket logtab[M+1];
i64 up(big a,big b){assert(a>=0 && b>0); return (a+b-1)/b;}
std::string digits(big a){
    std::string s;do{s.push_back('0'+a%10);a/=10;}while(a);
    std::reverse(s.begin(),s.end());return s;
}
void prepare(){
    for(i64 i=M;i<2*M;++i){
        // Midpoint and secant bound integral of the convex function 1/t.
        i64 down=2*L/(2*i+1),above=up(big(L)*(2*i+1),big(2)*i*(i+1));
        logtab[i-M+1]={logtab[i-M].l+down,logtab[i-M].r+above};
    }
}
Bracket logfrac(i64 a,i64 b){
    assert(a>=b && b>0);
    int k=0;while(a>=2*b){b*=2;k++;}
    // interpolate over fractional last cell with left/right endpoint rectangles
    i64 j=(a-b)*M/b, d=(a-b)*M%b;
    i64 lo=big(L)*d/(big(b)*(M+j+1)),hi=up(big(L)*d,big(b)*(M+j));
    return {logtab[j].l+k*logtab[M].l+lo,logtab[j].r+k*logtab[M].r+hi};
}
struct Bounds{
    i64 x0,x,y,D,i;

    using seg=std::pair<i64,i64>;
    struct Complement{
        int n=0;
        std::array<seg,12> part;
        void add(i64 l,i64 h){if(l<h)part[n++]={l,h};}
    };
    Complement rest(int add=5)const {
        Complement result;
        using seg=std::pair<i64,i64>;
        std::array<seg,12> list;
        int n=0;
        i64 zmin=4*i*i, zmax=x;
        auto segment=[&](i64 l,i64 r){
            l=std::max(zmin,l);r=std::min(zmax,r);
            if(l<r)list[n++]={l,r};
        };
        const i64 h=x+y-D;
        if(add>=5)segment(8*x-4*D,x);
        if(add>0)segment(0,2*D-3*y);
        if(add>=2 && 15*y<8*D)return result;
        if(add>=3) {
            if(5*y+2*x<4*D && 3*y<D+x0 && 7*y<4*D) return result;
            if(5*y+2*x<4*D && 3*y+4*x<4*D && 9*y+2*x<6*D && 13*y-2*x0<6*D && 5*y-2*x0<2*D)return result;
        }
        if(add>=4 && 7*y<4*D) {
           // middle left piece r=(x-z/2)/D, ensure 2r>5y-2, r<2-3y
           // z=2Xt at upper x, at lower x decrease r by at most (x-x0)/D.
           segment(2*(x+3*y-2*D),2*x0-5*y+2*D);
        }
        for(int rev=0;rev<2;++rev){
            auto either=[&](i64 l,i64 r){
                if(rev)segment(2*x-r,2*x-l);
                else segment(l,r);
            };
            if(2*x+3*y<3*D)either(2*h,2*(4*D-5*x-2*y));
            for(int k=2;k<=3;++k)if(2*k*h<y)
                either(4*h+2*(2*y-D)/(k-1),2*x-2*(2*k-1)*h);
        }
        // disjoint complement obtained by repeatedly subtracting calibrated segments
        for(int j=1;j<n;++j)for(int a=j;a>0 && list[a]<list[a-1];--a)std::swap(list[a],list[a-1]);
        list[n]={zmax,zmax};

        i64 lo=zmin;
        for(int j=0;j<=n;++j){
            auto [l,r]=list[j];
            result.add(lo,l);
            lo=std::max(lo,r);
        }
        return result;
    }
    i64 mass(i64 lo,i64 hi)const{
        if(lo>=hi)return 0;
        assert(0<lo && hi<=x);
        i64 cost=logfrac(2*x-lo,lo).r-logfrac(2*x-hi,hi).l;
        assert(cost>=0 && cost<=64*L);
        return up(big(cost)*(S/L)*(x-x0)*D,big(x)*(D-x));
    }
};
big coupled(const Bounds &a,const Bounds &b,int steps){
    auto A=a.rest(), B=b.rest();
    big result=0;
    auto D=a.D;
    for(int i=0;i<A.n;++i)for(int j=0;j<B.n;++j){
        auto [l,r]=A.part[i];
        auto [v,w]=B.part[j];
        result+=big(a.mass(std::max(l,D-v),r))*b.mass(v,w);
        l=std::max(l,D-w);
        r=std::min(r,D-v);
        if(l>=r)continue;
        // Integrate over z+w'>=D. The outer density falls on z<=X.
        // The inner mass G(z)=integral_(D-z)^w f_Y is increasing convex.
        // Opposite monotonicity and the trapezoid inequality give an upper bound.
        auto z0=l,g0=b.mass(D-l,w);
        for(int k=1;k<=steps;++k){
            auto z1=l+(r-l)*k/steps;
            if(z0==z1)continue;
            auto g1=b.mass(D-z1,w);
            result+=(big(a.mass(z0,z1))*(g0+g1)+1)/2;
            z0=z1;g0=g1;
        }
    }
    return result;
}
int main(int argc,char** argv){
    i64 n=(argc>1?std::atoll(argv[1]):1024);
    int steps=(argc>2?std::atoi(argv[2]):8);
    assert(16<=n && n<=16384 && 1<=steps && steps<=65536);
    prepare();
    i64 D=6*n*n, logD=0;
    while((i64(1)<<logD)<D)++logD;
    i64 strip=up(big(S)*9*(1+logD),D);
    big raw=big(strip)*S;
    for(i64 i=1;i<n;i++){
        i64 x0=D/2+i*i,x=x0+2*i+1;
        for(i64 j=1;j<=i;j++){
            i64 y0=D/2+j*j,y=y0+2*j+1;
            auto one=coupled(Bounds{x0,x,y,D,i},Bounds{y0,y,x,D,j},steps);
            raw+=one*(i==j?1:2);
        }
    }
    i64 mass=up(raw*1000000000,big(S)*S);
    std::cout<<"{\"grid\":"<<n<<",\"steps\":"<<steps<<",\"scale_square\":\""<<digits(big(S)*S)
             <<"\",\"upper_num\":\""<<digits(raw)<<"\",\"upper_1e9\":"<<mass
             <<",\"positive_lower_1e9\":"<<(1000000000-4*mass)<<"}\n";
}
