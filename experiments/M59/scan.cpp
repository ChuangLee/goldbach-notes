// Forward experiment. One fixed even N for each full window. No inference from primality averages.
#include <algorithm>
#include <array>
#include <cassert>
#include <cstdint>
#include <iostream>
#include <numeric>
#include <vector>
using namespace std;
using i64 = int64_t;
struct Hit {int e,c,v,a,q,k;};
struct Source {int a,u,t,q;};
vector<vector<int>> fractions;
vector<int> lp;
void prepare(int hi,int D){
    lp.assign(hi+1,0);
    for(int p=2;p<=hi;p++) if(!lp[p]){
        lp[p]=p;
        if(i64(p)*p<=hi)for(int j=p*p;j<=hi;j+=p)if(!lp[j])lp[j]=p;
    }
    fractions.resize(D+1);
    for(int e=2;e<=D;e++)if(e!=3)
        for(int c=1;c<e;c++)if(gcd(c,e)==1)fractions[e].push_back(c);
}
bool pp(int n,int x){return lp[x]==x && lp[n-x]==n-x;}
vector<Hit> first(int n,int x,int R,int D){
    vector<Source> S;
    for(int a:{1,2}){
        int u=a==1?x:n-x;
        if(u==lp[u])continue;
        for(int w=u;w>1;){
            int q=lp[w];
            S.push_back({a,u,3*u-a*n,q});
            while(w%q==0)w/=q;
        }
    }
    vector<Hit> out;
    for(int e=2;e<=D;e++){
        if(e==3)continue;
        for(auto [a,u,t,q]:S){
            if(q>e*a*R+(e-1)*abs(t) && (i64(3)*(u/q))%e)continue;
            // Direct physical search, without predicting a determinant or its sign.
            for(int c:fractions[e]){
                i64 middle=i64(c)*n;
                i64 mod=i64(e)*q;
                i64 h=middle/(2*mod)*2+1;
                if(h<=1 || h*q>=n-1 || abs(h*mod-middle)>e*R)continue;
                int v=int(h*q);
                i64 k=i64(a)*e*h-3LL*c*(u/q);
                assert(i64(a)*e*v-3LL*c*u==k*q);
                out.push_back({e,c,v,a,q,int(k)});
            }
        }
        if(!out.empty())break;
    }
    return out;
}
bool jumps(const vector<Hit>& H){
    if(H.empty() || H[0].e<=31)return false;
    for(auto h:H)if(abs(h.k)<=1)return false;
    return true;
}
void dump(const vector<Hit>& H){
    cout<<"[";
    for(size_t j=0;j<H.size();j++){
        auto [e,c,v,a,q,k]=H[j];
        if(j)cout<<",";
        cout<<"["<<e<<","<<c<<","<<v<<","<<a<<","<<q<<","<<k<<"]";
    }
    cout<<"]";
}
int main(int argc,char** argv){
    int lo=10000, hi=30000000, R=5, D=90;
    if(argc==5){lo=stoi(argv[1]); hi=stoi(argv[2]); R=stoi(argv[3]); D=stoi(argv[4]);}
    assert(10000<=lo && lo<=hi && hi<=250000000 && R>=4 && R<=30 && D>=32 && D<=500);
    prepare(hi,D);
    int rough=0,covered=0,one=0,two=0,equal=0,primitive=0;
    for(int n=lo+(8-lo%6)%6;n<=hi;n+=6){
        int W=n/3;
        for(int h=1-R;h<=R-6;h++){
            int x=W+h;
            if(x%6!=1 || abs(3*h-2)>3*R || abs(3*(h+6)-2)>3*R)continue;
            if(min({lp[x],lp[x+6],lp[n-x],lp[n-x-6]})<=31)continue;
            ++rough;
            bool ok=true;
            for(int j=1-R;j<=R;j++)
                if(abs(3*j-2)<=3*R && (W+j)%2 && pp(n,W+j)){ok=false;break;}
            if(!ok)continue;
            ++covered;
            auto L=first(n,x,R,D),H=first(n,x+6,R,D);
            bool l=jumps(L),r=jumps(H);
            if(l||r)++one;
            if(!l || !r)continue;
            ++two;
            if(L[0].e==H[0].e)++equal;
            bool coprime=true;
            for(auto& A:{L,H})for(auto v:A)if(gcd(v.a,v.c)>1)coprime=false;
            if(coprime)++primitive;
            cout<<"["<<n<<","<<x<<",";
            dump(L);cout<<",";dump(H);cout<<"]\n";
        }
    }
    cerr<<"{\"lo\":"<<lo<<",\"hi\":"<<hi<<",\"R\":"<<R<<",\"D\":"<<D
        <<",\"rough\":"<<rough<<",\"covered\":"<<covered<<",\"either\":"<<one
        <<",\"both\":"<<two<<",\"equal\":"<<equal<<",\"coprime\":"<<primitive<<"}\n";
}
