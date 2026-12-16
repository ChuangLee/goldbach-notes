// c++ -O3 -std=c++17 capacity.cpp -o capacity && ./capacity 2048
// Exact upper bound. All arguments of logarithms are positive rationals.
// Floor/ceiling sums for the integral of 1/t on [1,2] bound each logarithm.
#include <algorithm>
#include <array>
#include <cassert>
#include <cstdint>
#include <cstdlib>
#include <iostream>
#include <string>
#include <vector>
using I=int64_t; using W=__int128_t;
constexpr I M=1<<17, R=I(1)<<36, T=I(1)<<48;
I lower_log[M+1], upper_log[M+1];
I ceildiv(W a,W b){ assert(a>=0 && b>0); return I((a+b-1)/b); }
std::string str128(W a){
    std::string out;
    do {out+=char(a%10+'0');a/=10;}while(a);
    std::reverse(out.begin(),out.end());return out;
}
void init(){
    for(I i=1;i<=M;i++){
        lower_log[i]=lower_log[i-1]+R/(M+i);
        upper_log[i]=upper_log[i-1]+ceildiv(R,M+i-1);
    }
}
I logratio(I a,I b,bool high){
    assert(a>=b && b>0);
    I k=0;
    while(a>=2*b){b*=2;k++;}
    I r=(a-b)*M;
    if(high)return k*upper_log[M]+upper_log[(r+b-1)/b];
    return k*lower_log[M]+lower_log[r/b];
}
struct Pair{I a,b;};
I residual(I X,I Y,I S,I Dmin,I n1,I n2,int K){
    // Upper right corner x=X/S,y=Y/S. d=Dt/(2S), Dt in (Dmin,X).
    I h=X+Y-S, t=2*X;
    std::array<Pair,6> use;
    int z=0;
    auto interval=[&](I a,I b){
        if(a>=b)return;
        use[z++]={a,b};
        use[z++]={t-b,t-a};
    };
    if(2*X+3*Y<3*S)interval(2*h,2*(4*S-5*X-2*Y));
    if(K>=2 && 4*h<Y)interval(4*h+2*(2*Y-S),2*(X-3*h));
    if(K>=3 && 6*h<Y)interval(4*h+(2*Y-S),2*(X-5*h));
    for(int i=1;i<z;i++){
        Pair v=use[i];int j=i;
        while(j && use[j-1].a>v.a){use[j]=use[j-1];--j;}
        use[j]=v;
    }
    I at=Dmin,total=0;
    auto gap=[&](I a,I b){
        if(a<b)total+=logratio(t-a,a,true)-logratio(t-b,b,false);
    };
    for(int i=0;i<z && at<X;i++){
        gap(at,std::min(X,use[i].a));
        at=std::max(at,use[i].b);
    }
    gap(at,X);
    assert(total>=0 && total<64*R);
    return ceildiv(W(total)*(T/R)*n1,n2);
}
int main(int argc,char**argv){
    init();
    I N=argc>1?std::atoll(argv[1]):2048;
    int K=argc>2?std::atoi(argv[2]):3;
    assert(32<=N && N<=16384 && 1<=K && K<=3);
    I S=6*N*N,lg=1;
    while((I(1)<<lg)<S)lg++;
    I strip=ceildiv(W(T)*9*(1+lg),S);
    W mass=W(strip)*T;
    for(I i=1;i<N;i++){
        I X=S/2+(i+1)*(i+1),n1=S*(2*i+1),n2=X*(S-X);
        for(I j=i;j<N;j++){
            I Y=S/2+(j+1)*(j+1);
            I a=residual(X,Y,S,4*i*i,n1,n2,K);
            I b=residual(Y,X,S,4*j*j,S*(2*j+1),Y*(S-Y),K);
            mass+=W(a)*b*(1+(i<j));
        }
    }
    W den=W(T)*T;
    std::cout<<"{\"grid\":"<<N<<",\"K\":"<<K<<",\"strip_scaled\":"<<strip;
    std::cout<<",\"upper_num\":\""<<str128(mass)<<"\",\"den\":\""<<str128(den)<<"\"";
    std::cout<<",\"upper_mass_ceiling_1e9\":"<<ceildiv(mass*1000000000LL,den)<<"}\n";
}
