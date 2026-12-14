// Build a joint table of all monotone output pairs by their two cofactors.
// The last layer is a stream; only the layer below it is used to compute a row.
#include <algorithm>
#include <array>
#include <cassert>
#include <cstdint>
#include <iostream>
#include <map>
#include <unordered_map>
#include <vector>

namespace {
using U=uint32_t;
constexpr int BIG=9999;
struct Costs {
    int full=0,raw[2]={},all[4]={},first[4]={};
};
struct Function {
    U mask;
    int a[5],b[5];
    Function(U f):mask(f),a{},b{}{}
};
struct Group {
    uint64_t count=0;
    U f,g;
    Costs c;
};
// Optional independent check of the six-dimensional obstruction search.
// Keep all ordered pairs, including trivial and duplicate questions.
struct Heads {
    uint8_t price=0, ok=0;
};
struct Layer {
    int n=0;
    U size=1;
    std::vector<Function> func{0,1};
    std::vector<Costs> table=std::vector<Costs>(4);
    Layer()=default;
    Layer(int dim,const Layer &prev,std::vector<Heads>* summary=nullptr):n(dim),size(1u<<n){
        assert(n==prev.n+1);
        int k=int(prev.func.size());
        std::unordered_map<U,int> locate;
        for(int i=0;i<k;++i) locate[prev.func[i].mask]=i;
        func.clear();
        for(auto &a:prev.func) for(auto &b:prev.func){
            if(a.mask&~b.mask) continue;
            Function f(a.mask|(b.mask<<prev.size));
            for(int j=0;j<n;++j){
                U lo=0,hi=0;
                for(U z=0;z<prev.size;++z){
                    U low=z&((1u<<j)-1), t=low+2*(z-low);
                    lo|=((f.mask>>t)&1)<<z;
                    hi|=((f.mask>>(t+(1u<<j)))&1)<<z;
                }
                f.a[j]=locate.at(lo);
                f.b[j]=locate.at(hi);
            }
            func.push_back(f);
        }
        int d=int(func.size());
        if(n<=4) table.resize(d*d);
        if(summary) summary->resize(d*d);
        const U high=size==32?~0u:(1u<<size)-1;
        U support[6]={};
        for(U i=0;i<size;i++) support[__builtin_popcount(i)]|=1u<<i;
        std::map<int,Group> classes;
        for(int i=0;i<d;++i){
            for(int j=n<5||summary?0:i+1;j<d;++j){
                const auto &x=func[i],&y=func[j];
                Costs v;
                U z[4]={x.mask,y.mask,x.mask&y.mask,x.mask|y.mask};
                int open=0;
                for(int t=0;t<4;++t) if(z[t] && z[t]!=high) open|=1<<t;
                if(open){
                    v.full=BIG;
                    std::fill_n(v.first,4,BIG);
                    std::fill_n(v.raw,2,BIG);
                    std::fill_n(v.all,4,BIG);
                    for(int h=0;h<n;++h){
                        U u0=prev.func[x.a[h]].mask,u1=prev.func[x.b[h]].mask;
                        U v0=prev.func[y.a[h]].mask,v1=prev.func[y.b[h]].mask;
                        if(u0==u1 && v0==v1) continue;
                        const Costs &a=prev.table[x.a[h]*k+y.a[h]];
                        const Costs &b=prev.table[x.b[h]*k+y.b[h]];
                        bool can[4]={u0!=u1,v0!=v1,(u0&v0)!=(u1&v1),(u0|v0)!=(u1|v1)};
                        v.full=std::min(v.full,int(size)+a.full+b.full);
                        for(int t=0;t<4;++t) if(can[t]){
                            v.first[t]=std::min(v.first[t],int(size)+a.first[t]+b.first[t]);
                            if(t<2) v.raw[t]=std::min(v.raw[t],int(size)+a.raw[t]+b.raw[t]);
                            v.all[t]=std::min(v.all[t],int(size)+a.all[t]+b.all[t]);
                        }
                    }
                    int bestRaw=std::min(v.raw[0],v.raw[1]);
                    int bestAll=*std::min_element(v.all,v.all+4);
                    assert(v.full<=bestAll && bestAll<=bestRaw && bestRaw<=int(n*size));
                    for(int t=0;t<4;t++) if(!(open>>t&1)){
                        if(t<2) v.raw[t]=bestRaw;
                        v.first[t]=v.full;
                        v.all[t]=bestAll;
                    }
                }
                if(n<5) table[i*d+j]=v;
                int first=0,all=0,raw=0;
                for(int t=0;t<4;t++){
                    if(v.first[t]==v.full) first|=1<<t;
                    if(v.all[t]==v.full) all|=1<<t;
                    if(t<2 && v.raw[t]==v.full) raw|=1<<t;
                }
                if(summary){
                    assert(v.full<256 && first==all && (first&3)==raw && raw);
                    (*summary)[i*d+j]={uint8_t(v.full),uint8_t(first)};
                }
                if(j<=i || !x.mask || y.mask==high) continue;
                assert(open==15);
                int d0=0,d1=0;
                while(!(support[n-d0]&~z[3])) ++d0;
                while(!(support[d1]&z[2])) ++d1;
                int key=first+16*all+256*raw+1024*d0+8192*d1;
                auto &r=classes[key];
                if(!r.count) {r.f=x.mask;r.g=y.mask;r.c=v;}
                r.count++;
            }
        }
        std::cout<<n<<" "<<d<<" "<<classes.size()<<"\n";
        uint64_t tot=0;
        for(auto &[key,r]:classes){
            tot+=r.count;
            std::cout<<key<<" "<<r.count<<" "<<r.f<<" "<<r.g<<" "<<r.c.full;
            for(int p:r.c.raw) std::cout<<" "<<p;
            for(int p:r.c.all) std::cout<<" "<<p;
            for(int p:r.c.first) std::cout<<" "<<p;
            std::cout<<"\n";
        }
        assert(tot==uint64_t(d-2)*(d-3)/2);
    }
};

// No symmetry reduction on the five remaining coordinates. The input pair
// is ordered and the designated last probe has a low child blocking b.
void verify(const Layer &l,const std::vector<Heads>& summary){
    const auto &p=l.func;
    int d=int(p.size());
    auto at=[&](int f,int g){return summary[f*d+g];};
    std::vector<std::pair<int,int>> bad;
    int splice[168][168];
    for(auto &row:splice) std::fill_n(row,168,-1);
    for(int i=0;i<d;++i){
        assert(p[i].a[4]<168 && p[i].b[4]<168);
        splice[p[i].a[4]][p[i].b[4]]=i;
        for(int j=0;j<d;++j) if(!(at(i,j).ok&2)) bad.emplace_back(i,j);
    }
    auto begin=[&](int a,int b,int c,int e){
        Heads low=at(a,b),high=at(c,e);
        U f=p[a].mask,g=p[b].mask,h=p[c].mask,k=p[e].mask;
        int license=(a!=c)+2*(b!=e)+4*((f&g)!=(h&k))+8*((f|g)!=(h|k));
        return std::pair{low.price+high.price+64,license&low.ok&high.ok};
    };
    uint64_t total[4]={};
    auto inspect=[&](int f,int g,int h,int k){
        auto [best,ok]=begin(f,g,h,k);
        assert(!(ok&3));
        for(int t=0;t<5;++t){
            int a=splice[p[f].a[t]][p[h].a[t]],b=splice[p[g].a[t]][p[k].a[t]];
            int c=splice[p[f].b[t]][p[h].b[t]],e=splice[p[g].b[t]][p[k].b[t]];
            assert(a>=0 && b>=0 && c>=0 && e>=0);
            auto [cost,jobs]=begin(a,b,c,e);
            if(cost<best){++total[0];return;}
            if(cost==best) ok|=jobs;
        }
        if(ok&3){++total[1];return;}
        if(ok){++total[2];return;}
        ++total[3];
        std::cout<<"W "<<p[f].mask<<" "<<p[g].mask<<" "<<p[h].mask<<" "<<p[k].mask<<" "<<best<<"\n";
    };
    for(auto [f,g]:bad){
        for(int k=0;k<d;++k)
            if(k!=g && !(p[g].mask&~p[k].mask)) inspect(f,g,f,k);
        for(auto [k,h]:bad)
            if(k!=g && h!=f && !(p[g].mask&~p[k].mask) && !(p[f].mask&~p[h].mask))
                inspect(f,g,h,k);
    }
    std::cout<<"V "<<bad.size();
    for(auto n:total) std::cout<<" "<<n;
    std::cout<<"\n";
}
}

int main(int argc,char **){
    Layer x;
    std::vector<Heads> summary;
    for(int i=1;i<=5;i++) x=Layer(i,x,argc>1 && i==5 ? &summary : nullptr);
    if(argc>1) verify(x,summary);
}
