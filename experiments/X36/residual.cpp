// A choice of variable order affects representation, never probe order.
// Five reduced roots are the complete remaining decision problem.
// Read profiles and public truth only, build once, price at three biases.
#include <algorithm>
#include <array>
#include <cassert>
#include <cstdint>
#include <iostream>
#include <limits>
#include <map>
#include <stdexcept>
#include <unordered_map>
#include <vector>

namespace {
using U=uint32_t;
using W=uint64_t;
using B=uint8_t;
using Key=std::array<U,5>;
using Pair=std::array<U,2>;
constexpr W INF=std::numeric_limits<W>::max();
constexpr B NA=64;
constexpr int questions[]={1,2,3,5,6};
constexpr int FREE=0,RAW=1,MORE=2,FIXED=3,FLEX=4;
struct Hash {
    template<typename T> size_t operator()(const T &key) const {
        W n=0;
        for(U v:key) n=(n^v)*1099511628211ull;
        return n^(n>>32);
    }
};
struct Move { U a,b; B word,can; };
struct Vertex { U start,end; B live,answer; };
struct Cell { U x,lo,hi,support; };

struct Graph {
    U n,width=0,offset[17]{},word[20]{},wordmask[16]{};
    std::vector<U> truth;
    std::vector<Cell> cells{{},{}};
    std::unordered_map<std::array<U,3>,U,Hash> labels;
    std::unordered_map<Pair,Pair,Hash> split;
    std::unordered_map<Key,U,Hash> ids;
    std::vector<Vertex> rows;
    std::vector<Move> edges;
    U root;

    U unique(U x,U a,U b) {
        if(a==b) return a;
        auto p=labels.emplace(std::array<U,3>{x,a,b},cells.size());
        if(p.second) cells.push_back({x,a,b,(1u<<x)|cells[a].support|cells[b].support});
        return p.first->second;
    }
    // Positive at any site of the word releases its unpaid siblings.
    U build(U mask,U i,U j) {
        if(i==n) return (truth[mask]>>j)&1u;
        U a=build(mask,i+1,j);
        U b=build(mask|(1u<<i),i+1,j);
        for(U x=offset[i+1];x>offset[i];--x) a=unique(x-1,a,b);
        return a;
    }
    Pair restrict_bit(U f,U x) {
        const Cell v=cells[f];
        if(!(v.support>>x&1)) return {f,f};
        if(x==v.x) return {v.lo,v.hi};
        Pair key{f,x};
        auto it=split.find(key);
        if(it!=split.end()) return it->second;
        Pair l=restrict_bit(v.lo,x),h=restrict_bit(v.hi,x);
        Pair value{unique(v.x,l[0],h[0]),unique(v.x,l[1],h[1])};
        split.emplace(key,value);
        return value;
    }
    U visit(const Key &s) {
        auto it=ids.find(s);
        if(it!=ids.end()) return it->second;
        U active=0;
        B live=0,answer=0;
        for(int j=0;j<5;j++){
            active|=cells[s[j]].support;
            if(s[j]>1) live|=1u<<j;
            if(j<3 && s[j]==1) answer|=1u<<j;
        }
        Move buf[16];
        int m=0;
        while(active) {
            U x=__builtin_ctz(active),w=word[x];
            active&=~wordmask[w];  // symmetric OR copies, same price and prior
            B can=0;
            Key a,b;
            for(int j=0;j<5;j++) {
                auto ab=restrict_bit(s[j],x);
                a[j]=ab[0]; b[j]=ab[1];
                if(a[j]!=b[j]) can|=1u<<j;
            }
            assert(can&7);
            U left=visit(a),right=visit(b);
            buf[m++]={left,right,B(w),can};
        }
        if(rows.size()>6000000 || edges.size()>75000000)
            throw std::runtime_error("quotient exceeds in-memory limits");
        U start=edges.size(),id=rows.size();
        edges.insert(edges.end(),buf,buf+m);
        rows.push_back({start,U(edges.size()),live,answer});
        ids.emplace(s,id);
        return id;
    }
    explicit Graph(int size):n(size) {
        if(n<1||n>16) throw std::runtime_error("bad width");
        for(U i=0;i<n;i++) {
            int k;
            if(!(std::cin>>k)||k<1||k>20||width+U(k)>20) throw std::runtime_error("bad count");
            while(k--) { wordmask[i]|=1u<<width; word[width++]=i; }
            offset[i+1]=width;
        }
        truth.resize(1u<<n);
        for(U &t:truth) {
            if(!(std::cin>>t)||t>7) throw std::runtime_error("bad truth");
            if((t&6)==6) t|=8;
            if(t&6) t|=16;
        }
        Key initial;
        for(int j=0;j<5;j++) initial[j]=build(0,0,j);
        root=visit(initial);
        labels.clear(); split.clear(); ids.clear();
    }
};

struct Price {
    // No caller (free/fixed), then each inherited caller from two banks.
    W free,fixed,raw[3],more[5];
    U menu[5];
    B r[3],e[5];
};

template<typename T> T best(const T *p,int n) { return *std::min_element(p,p+n); }
int first(B live) {
    for(int j:{0,4,2,1}) if(live>>j&1) return j;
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
    Strategy(const Graph &graph,int yes,int den):g(graph),table(g.rows.size()),u(yes),d(den),mass(1) {
        for(U i=0;i<g.width;i++) mass*=d; // d<=4, width<=20
        for(U i=0;i<g.rows.size();i++) solve(i);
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
    int walk(U id,int mode,int held=-1) {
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
        for(int t=-1;t<top;t++) {
            if(t<0 && held<0) continue;
            if(t>=0 && (t==held || (held>=0 && mode<FLEX))) continue;
            int job=t<0?held:t;
            if(mode==FREE && job!=0) continue;
            if(mode==FIXED && job!=first(v.live)) continue;
            for(U i=v.start;i<v.end;i++) {
                const Move &m=g.edges[i];
                if(mode!=FREE && !(m.can>>job&1)) continue;
                const auto &a=table[m.a],&b=table[m.b];
                if(fee(cost(a,job),cost(b,job))!=cost(p,held)) continue;
                int switched=held>=0 && held!=job;
                if(mode>=FLEX && switched+std::max(stops(a,job),stops(b,job))!=stops(p,held)) continue;
                int next=mode==FREE?-1:job;
                Node key{mode==FREE?0:questions[job],m.word,walk(m.a,mode,next),walk(m.b,mode,next)};
                auto ins=ids.emplace(key,nodes.size());
                if(ins.second) nodes.push_back(key);
                return ins.first->second;
            }
        }
        throw std::runtime_error("no certified move");
    }
    void send() {
        const auto &p=table[g.root];
        std::cout<<"{\"mass\":"<<mass<<",\"loss\":["<<p.free<<","<<best(p.raw,3)<<","
                 <<best(p.more,5)<<","<<p.fixed<<"],\"interrupt\":["<<int(best(p.r,3))<<","
                 <<int(best(p.e,5))<<"],\"menus\":"<<menus(p)<<",\"root\":[";
        for(int m=0;m<6;m++) std::cout<<(m?",":"")<<walk(g.root,m);
        std::cout<<"],\"nodes\":[";
        for(size_t i=0;i<nodes.size();i++) {
            auto &v=nodes[i];
            std::cout<<(i?",":"")<<"["<<v[0]<<","<<v[1]<<","<<v[2]<<","<<v[3]<<"]";
        }
        std::cout<<"]}";
    }
};
}

int main() {
    std::ios::sync_with_stdio(false);
    try {
        int n;
        while(std::cin>>n) {
            Graph g(n);
            std::cout<<"{\"states\":"<<g.rows.size()<<",\"moves\":"<<g.edges.size()
                     <<",\"bdd\":"<<g.cells.size()<<",\"plans\":[";
            Strategy(g,1,4).send(); std::cout<<",";
            Strategy(g,1,2).send(); std::cout<<",";
            Strategy(g,3,4).send(); std::cout<<"]}\n"<<std::flush;
        }
    } catch(const std::exception &e) {
        std::cerr<<e.what()<<'\n';
        return 2;
    }
}
