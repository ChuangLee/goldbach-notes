// Public 4-dimensional centered reports. Share the price across all orbits.
// Restore the original word order before resolving ties of the six policies.
#include <algorithm>
#include <array>
#include <bitset>
#include <cassert>
#include <cstdint>
#include <iostream>
#include <limits>
#include <map>
#include <stdexcept>
#include <string>
#include <unordered_map>
#include <vector>

namespace {
using U=uint32_t;
using W=uint64_t;
using B=uint8_t;
using Pair=std::array<U,2>;
constexpr W INF=std::numeric_limits<W>::max();
constexpr B NA=64;
constexpr int questions[]={1,2,3,5,6};
constexpr int FREE=0,RAW=1,FIXED=3,FLEX=4;
struct Move { U a,b; B word,can; };
struct Vertex { U start,end; B live,answer; };
#include "orbit.hpp"

struct Price {
    // No caller (free/fixed), then each inherited caller from two banks.
    W free,fixed,raw[3],more[5];
    U menu[5];
    B r[3],e[5];
};

template<typename T> T best(const T *p,int n) { return *std::min_element(p,p+n); }
std::array<int,5> order{0,4,2,1,3};
int first(B live) {
    for(int j:order) if(live>>j&1) return j;
    return -1;
}
U includes(int j) {
    U x=0;
    for(U m=0;m<32;m++) if(m>>j&1) x|=1u<<m;
    return x;
}
const U allowed[]={includes(0),includes(1),includes(2),includes(3),includes(4)};
U menus(const Price &p) {
    U x=0;
    for(U y:p.menu) x|=y;
    return x;
}

struct Strategy {
    const Graph &g;
    std::vector<Price> table;
    int u,d;
    W mass;
    using Node=std::array<int,4>;
    std::vector<Node> nodes;
    std::map<Node,int> ids;

    W fee(W a,W b) const {
        W sum=(d-u)*a+u*b;
        assert(sum%d==0);
        return mass+sum/d;
    }
    Strategy(const Graph &graph,int yes,int den,bool orders):g(graph),table(orders?0:g.rows.size()),u(yes),d(den),mass(1) {
        if(!orders) for(U i=0;i<g.width;i++) mass*=d; // 24 * 4^25 < 2^55
        for(U i=0;i<table.size();i++) solve(i);
    }
    void solve(U k) {
        const Vertex &v=g.rows[k];
        Price &p=table[k];
        if(!v.live) {
            std::fill_n(p.menu,5,~0u);
            return;
        }
        int ordered=first(v.live);
        p.free=p.fixed=INF;
        std::fill_n(p.raw,3,INF);
        std::fill_n(p.more,5,INF);
        std::fill_n(p.r,3,NA);
        std::fill_n(p.e,5,NA);
        for(U i=v.start;i<v.end;i++) {
            const Move &m=g.edges[i];
            const Price &a=table[m.a],&b=table[m.b];
            p.free=std::min(p.free,fee(a.free,b.free));
            if(m.can>>ordered&1) p.fixed=std::min(p.fixed,fee(a.fixed,b.fixed));
            for(U w=m.can;w;w&=w-1) {
                int j=__builtin_ctz(w);
                if(j<3) p.raw[j]=std::min(p.raw[j],fee(a.raw[j],b.raw[j]));
                p.more[j]=std::min(p.more[j],fee(a.more[j],b.more[j]));
            }
        }
        for(U i=v.start;i<v.end;i++) {
            const Move &m=g.edges[i];
            const Price &a=table[m.a],&b=table[m.b];
            if(fee(a.free,b.free)!=p.free) continue;
            for(U w=m.can;w;w&=w-1) {
                int j=__builtin_ctz(w);
                p.menu[j]|=a.menu[j]&b.menu[j]&allowed[j];
                if(j<3) p.r[j]=std::min(p.r[j],std::max(a.r[j],b.r[j]));
                p.e[j]=std::min(p.e[j],std::max(a.e[j],b.e[j]));
            }
        }
        B r=best(p.r,3),e=best(p.e,5);
        W raw=best(p.raw,3),more=best(p.more,5);
        U ok=menus(p);
        assert(e<=r && r<NA && p.free<=more && more<=std::min(p.fixed,raw));
        assert((e==0)==(more==p.free) && (r==0)==(raw==p.free));
        assert((e==0)==bool(ok>>31) && (r==0)==bool(ok>>7&1));
        for(int j=0;j<5;j++) {
            if(v.live>>j&1) {
                p.e[j]=std::min<B>(p.e[j],e+1);
                if(j<3) p.r[j]=std::min<B>(p.r[j],r+1);
            } else {
                p.more[j]=more; p.menu[j]=ok; p.e[j]=e;
                if(j<3) { p.raw[j]=raw; p.r[j]=r; }
            }
        }
    }
    using Orders=std::bitset<120>;
    std::vector<Orders> priorities() const {
        // A resolved job never returns. The first still live in an order
        // therefore remains in charge until the selected job is finished.
        Orders legal[32][32];
        std::array<int,5> order{0,1,2,3,4};
        int i=0;
        do {
            for(int live=1;live<32;live++) {
                int j=*std::find_if(order.begin(),order.end(),[&](int w){return live>>w&1;});
                for(int can=1;can<32;can++) if(can>>j&1) legal[live][can].set(i);
            }
            ++i;
        } while(std::next_permutation(order.begin(),order.end()));
        assert(i==120);
        std::vector<Orders> result(g.rows.size());
        // The full duplicate envelope includes 30 sites. Its value times
        // 4^30 can exceed 64 bits. Every conditional subcube divides exactly.
        using Wide=__uint128_t;
        const int shift=d==4?2:1;
        Wide base=Wide(1)<<(shift*g.width);
        std::vector<Wide> cost(g.rows.size(),0);
        for(U k=0;k<g.rows.size();k++) {
            auto &v=g.rows[k];
            if(!v.live) { result[k].set(); continue; }
            cost[k]=~Wide(0);
            for(U t=v.start;t<v.end;t++) {
                auto &m=g.edges[t];
                Wide sum=(d-u)*cost[m.a]+u*cost[m.b];
                assert(!(sum&(d-1)));
                Wide price=base+(sum>>shift);
                if(price<cost[k]) {
                    cost[k]=price;
                    result[k].reset();
                }
                if(price==cost[k])
                    result[k]|=result[m.a]&result[m.b]&legal[v.live][m.can];
            }
        }
        return result;
    }
    int walk(Position pos,U support,int mode,int held=-1) {
        U transform=0;
        U id=g.locate(pos,transform);
        const Vertex &v=g.rows[id];
        if(!v.live) return -1-v.answer;
        if(held>=0 && !(v.live>>held&1)) held=-1;
        const Price &p=table[id];
        bool small=mode==RAW||mode==FLEX;
        int top=small?3:5;
        auto cost=[&](const Price &s,int j) {
            if(mode==FIXED) return s.fixed;
            if(mode==FREE||mode>=FLEX) return s.free;
            auto q=small?s.raw:s.more;
            return j<0?best(q,top):q[j];
        };
        auto stops=[&](const Price &s,int j) {
            auto q=small?s.r:s.e;
            return j<0?best(q,top):q[j];
        };
        const auto &mapping=g.group.transform[transform];
        const Move *back[16]={};
        for(U i=v.start;i<v.end;i++) back[g.edges[i].word]=&g.edges[i];
        for(int t=-1;t<top;t++) {
            if(t<0 && held<0) continue;
            if(t>=0 && (t==held || (held>=0 && mode<FLEX))) continue;
            int job=t<0?held:t;
            if(mode==FREE && job!=0) continue;
            if(mode==FIXED && job!=first(v.live)) continue;
            for(U todo=pos.active;todo;todo&=todo-1) {
                U x=todo&-todo;
                auto match=back[__builtin_ctz(mapping[x])];
                if(!match) continue;
                const Move &m=*match;
                if(mode!=FREE && !(m.can>>job&1)) continue;
                const auto &a=table[m.a],&b=table[m.b];
                if(fee(cost(a,job),cost(b,job))!=cost(p,held)) continue;
                int switched=held>=0 && held!=job;
                if(mode>=FLEX && switched+std::max(stops(a,job),stops(b,job))!=stops(p,held)) continue;
                int next=mode==FREE?-1:job;
                int w=__builtin_ctz(x);
                Position lo=pos.step(w,false),hi=pos.step(w,true);
                U unused;
                assert(g.locate(lo,unused)==m.a && g.locate(hi,unused)==m.b);
                Node key{mode==FREE?0:questions[job],__builtin_popcount(support&(x-1)),
                         walk(lo,support,mode,next),walk(hi,support,mode,next)};
                auto ins=ids.emplace(key,nodes.size());
                if(ins.second) nodes.push_back(key);
                return ins.first->second;
            }
        }
        throw std::runtime_error("no certified move");
    }
    void send(Position pos) {
        nodes.clear(); ids.clear();
        U unused;
        const auto &p=table[g.locate(pos,unused)];
        W scale=1;
        for(U i=pos.width();i<g.width;i++) scale*=d;
        assert(p.free%scale==0 && p.fixed%scale==0 && best(p.raw,3)%scale==0 && best(p.more,5)%scale==0);
        std::cout<<"{\"mass\":"<<mass/scale<<",\"loss\":["<<p.free/scale<<","<<best(p.raw,3)/scale<<","
                 <<best(p.more,5)/scale<<","<<p.fixed/scale<<"],\"interrupt\":["<<int(best(p.r,3))<<","
                 <<int(best(p.e,5))<<"],\"menus\":"<<menus(p)<<",\"root\":[";
        for(int m=0;m<6;m++) std::cout<<(m?",":"")<<walk(pos,pos.active,m);
        std::cout<<"],\"nodes\":[";
        for(size_t i=0;i<nodes.size();i++) {
            auto &v=nodes[i];
            std::cout<<(i?",":"")<<"["<<v[0]<<","<<v[1]<<","<<v[2]<<","<<v[3]<<"]";
        }
        std::cout<<"]}";
    }
};
}

int main(int argc,char **argv) {
    std::ios::sync_with_stdio(false);
    try {
        bool orders=argc==2 && std::string(argv[1])=="--orders";
        if(argc==3 && std::string(argv[1])=="--priority") {
            std::string text=argv[2], sorted=text;
            std::sort(sorted.begin(),sorted.end());
            if(sorted!="12356") throw std::runtime_error("expected permutation of 12356");
            for(U i=0;i<5;i++) order[i]=std::string("12356").find(text[i]);
        } else if(argc>1 && !orders) throw std::runtime_error("optional --orders or --priority PERM");
        std::vector<B> truth(ALL);
        for(U i=0;i<ALL;i++) {
            U t;
            if(!(std::cin>>t)||t>7) throw std::runtime_error("bad truth table");
            truth[i]=t|((t&6)==6?8:0)|((t&6)?16:0);
            for(U a=i;a;a&=a-1) if(truth[i-(a&-a)]&~truth[i])
                throw std::runtime_error("nonmonotone");
        }
        Graph g(std::move(truth));
        U active,pair;
        std::vector<Position> requests;
        std::vector<size_t> starts;
        std::vector<U> roots;
        while(std::cin>>active) {
            if(!(std::cin>>pair) || !active || active>=ALL || (pair&~active))
                throw std::runtime_error("invalid mask");
            Position p{active,0,pair};
            if(p.width()>(orders?32:24)) throw std::runtime_error("too many addresses");
            g.width=std::max(g.width,U(p.width()));
            requests.push_back(p);
            roots.push_back(g.visit(p));
            starts.push_back(g.rows.size());
        }
        std::cout<<g.rows.size()<<" "<<g.edges.size()<<" "<<g.eligibility.size()<<"\n";
        for(size_t n:starts) std::cout<<n<<" ";
        std::cout<<"\n"<<std::flush;
        if(orders) {g.ids.clear(); g.ids.rehash(0);}
        for(Pair prior:{Pair{1,4},Pair{1,2},Pair{3,4}}) {
            Strategy s(g,prior[0],prior[1],orders);
            if(orders) {
                auto ok=s.priorities();
                for(U root:roots) std::cout<<ok[root]<<"\n";
            } else for(Position p:requests) {s.send(p); std::cout<<"\n";}
        }
    } catch(const std::exception &e) {
        std::cerr<<e.what()<<'\n';
        return 2;
    }
}
