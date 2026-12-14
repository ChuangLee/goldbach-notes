// Exact uniform prior on raw addresses. No hidden answers in this process.
// Group digits: 0 exhausted, 1 resolved positive, k+1 has k unpaid sites.
// A positive site resolves the OR of all remaining copies.
#include <algorithm>
#include <array>
#include <cassert>
#include <cstdint>
#include <iostream>
#include <map>
#include <memory>
#include <stdexcept>
#include <vector>

namespace {
using U=uint32_t;
using B=uint8_t;
constexpr int RAW=3, ALL=5;
constexpr U INF=1u<<29;
constexpr B NA=63;
constexpr int FREE=0, BASIC=1, MORE=2, FIXED=3, FLEX3=4, FLEX5=5;
constexpr int jobs[ALL]={1,2,3,5,6};
constexpr int priority[4]={0,4,2,1};

U allowed(int j) {
    U r=0;
    for (int k=0;k<32;++k) if ((k>>j)&1) r|=1u<<k;
    return r;
}
const U includes[5]={allowed(0),allowed(1),allowed(2),allowed(3),allowed(4)};

struct State {
    U mean[ALL];            // 2^N times the probability of each answer
    U cost[4];              // free, raw, expanded, fixed order
    U raw[RAW], more[ALL];  // arriving committed to j, continue if live
    U menus[ALL];           // bit K iff optimal with no interruption using K
    U open;
    B r[RAW], e[ALL];       // interruptions still needed on a free optimum
    B depth[2], live;
    U label(U mass) const {
        U v=0;
        for(int i=0;i<RAW;++i) v|=(mean[i]==mass)<<i;
        return v;
    }
};
struct Move {
    int atom;
    B can;
    U lo,hi;
};

struct Plan {
    int n;
    U mass=1, count=1;
    U step[16]{}, radix[16]{};
    std::unique_ptr<State[]> table;
    std::vector<B> truth;
    using Node=std::array<int,4>;
    std::map<Node,int> ids;
    std::vector<Node> nodes;

    explicit Plan(int width):n(width) {
        if(n<1 || n>16) throw std::runtime_error("bad width");
        for(int i=0;i<n;++i){
            int c;
            if(!(std::cin>>c) || c<1 || c>20 || mass>(1u<<(20-c))) throw std::runtime_error("bad multiplicity");
            mass<<=c;
            step[i]=count;
            radix[i]=c+2;
            if (count>16000000u/radix[i]) throw std::runtime_error("too many states");
            count*=radix[i];
        }
        truth.resize(1u<<n);
        for(U i=0;i<truth.size();++i){
            int v;
            if(!(std::cin>>v) || v<0 || v>7) throw std::runtime_error("bad truth table");
            truth[i]=v|((v&6)==6?8:0)|((v&6)?16:0);
            for(U t=i;t;t&=t-1)
                if(truth[i-(t&-t)]&~truth[i]) throw std::runtime_error("not monotone");
        }
        table.reset(new State[count]);
    }

    Move split(const State *row,U k,int i,U digit) const {
        U lo=k-(digit==2?2:1)*step[i], hi=k-(digit-1)*step[i];
        const State &a=row[lo],&b=row[hi];
        B can=0;
        for(int j=0;j<ALL;++j){
            assert(a.mean[j]<=b.mean[j]);
            if(a.mean[j]<b.mean[j]) can|=1<<j;
        }
        return {i,can,lo,hi};
    }

    static int first(B live) {
        for(int j:priority) if(live>>j&1) return j;
        return -1;
    }
    static void terminal(State &s) {
        std::fill_n(s.cost,4,0);
        std::fill_n(s.raw,RAW,0);
        std::fill_n(s.more,ALL,0);
        std::fill_n(s.menus,ALL,~U(0));
        std::fill_n(s.r,RAW,0);
        std::fill_n(s.e,ALL,0);
        s.depth[0]=s.depth[1]=s.live=0;
        s.open=~U(0);
    }

    void build() {
        U digits[16]={};
        for(U k=0;k<count;++k){
            State &s=table[k];
            U value=0;
            int m=0;
            Move a[16];
            for(int i=0;i<n;++i){
                if(digits[i]==1) value|=1u<<i;
                if(digits[i]>=2) a[m++]=split(table.get(),k,i,digits[i]);
            }
            for(int i=0;i<n && ++digits[i]==radix[i];++i) digits[i]=0;
            if(!m){
                for(int j=0;j<ALL;++j) s.mean[j]=mass*((truth[value]>>j)&1u);
                terminal(s);
                continue;
            }
            s.live=0;
            for(int j=0;j<ALL;++j){
                s.mean[j]=(table[a[0].lo].mean[j]+table[a[0].hi].mean[j])/2;
                if(s.mean[j] && s.mean[j]<mass) s.live|=1<<j;
            }
            if(!s.live){
                terminal(s);
                continue;
            }
            assert(s.live&7);
            const int short_job=first(s.live);
            std::fill_n(s.cost,4,INF);
            std::fill_n(s.raw,RAW,INF);
            std::fill_n(s.more,ALL,INF);
            for(int z=0;z<m;++z){
                const auto &v=a[z];
                if(!v.can) continue;
                const State &l=table[v.lo],&h=table[v.hi];
                s.cost[FREE]=std::min(s.cost[FREE],l.cost[FREE]+h.cost[FREE]);
                if(v.can>>short_job&1)
                    s.cost[FIXED]=std::min(s.cost[FIXED],l.cost[FIXED]+h.cost[FIXED]);
                for(U cur=v.can;cur;cur&=cur-1){
                    int j=__builtin_ctz(cur);
                    if(j<RAW) s.raw[j]=std::min(s.raw[j],l.raw[j]+h.raw[j]);
                    s.more[j]=std::min(s.more[j],l.more[j]+h.more[j]);
                }
            }
            s.cost[BASIC]=*std::min_element(s.raw,s.raw+RAW);
            s.cost[MORE]=*std::min_element(s.more,s.more+ALL);
            assert(s.cost[FREE]<=s.cost[MORE] && s.cost[MORE]<=std::min(s.cost[BASIC],s.cost[FIXED]));
            std::fill_n(s.menus,ALL,0);
            std::fill_n(s.r,RAW,NA);
            std::fill_n(s.e,ALL,NA);
            for(int z=0;z<m;++z){
                const auto &v=a[z];
                const State &l=table[v.lo],&h=table[v.hi];
                if(l.cost[FREE]+h.cost[FREE]!=s.cost[FREE]) continue;
                for(U cur=v.can;cur;cur&=cur-1){
                    int j=__builtin_ctz(cur);
                    s.menus[j]|=l.menus[j]&h.menus[j];
                    if(j<RAW) s.r[j]=std::min(s.r[j],std::max(l.r[j],h.r[j]));
                    s.e[j]=std::min(s.e[j],std::max(l.e[j],h.e[j]));
                }
            }
            s.open=0;
            for(int j=0;j<ALL;++j){
                s.menus[j]&=includes[j];
                s.open|=s.menus[j];
            }
            s.depth[0]=*std::min_element(s.r,s.r+RAW);
            s.depth[1]=*std::min_element(s.e,s.e+ALL);
            assert(s.depth[0]<NA && s.depth[1]<=s.depth[0]);
            assert(bool((s.open>>7)&1)==(s.depth[0]==0));
            assert(bool(s.open>>31)==(s.depth[1]==0));
            assert((s.depth[0]==0)==(s.cost[FREE]==s.cost[BASIC]));
            assert((s.depth[1]==0)==(s.cost[FREE]==s.cost[MORE]));
            for(U &x:s.cost){
                assert(x<INF && x%2==0);
                x=mass+x/2;
            }
            for(int j=0;j<ALL;++j){
                bool live=s.live>>j&1;
                if(j<RAW){
                    s.raw[j]=live ? mass+s.raw[j]/2 : s.cost[BASIC];
                    s.r[j]=live ? std::min<B>(s.r[j],1+s.depth[0]) : s.depth[0];
                }
                s.more[j]=live ? mass+s.more[j]/2 : s.cost[MORE];
                s.e[j]=live ? std::min<B>(s.e[j],1+s.depth[1]) : s.depth[1];
                if(!live) s.menus[j]=s.open;
            }
        }
    }

    // Reconstruct policies after the optimization. Only public data has arrived.
    // Ties: first avoid an immediate switch, then prefer lower job and site.
    int emit(U k,int mode,int old=-1){
        const State &s=table[k];
        if(!s.live) return -1-int(s.label(mass));
        if(old>=0 && !(s.live>>old&1)) old=-1;
        const int top=(mode==BASIC||mode==FLEX3)?RAW:ALL;
        const bool flex=mode>=FLEX3;
        const int fee=mode==FREE || flex ? FREE : mode;
        const B *needed=mode==FLEX3?s.r:s.e;
        const int target=flex?(old<0?s.depth[mode-FLEX3]:needed[old]):0;
        U goal=s.cost[fee];
        if(old>=0 && mode==BASIC) goal=s.raw[old];
        if(old>=0 && mode==MORE) goal=s.more[old];
        for(int turn=-1;turn<top;++turn){
            if(turn<0 && old<0) continue;
            if(turn>=0 && (turn==old || (old>=0 && !flex))) continue;
            int j=turn<0?old:turn;
            if(mode==FREE && j!=0) continue;
            if(mode==FIXED && j!=first(s.live)) continue;
            if(mode!=FREE && !(s.live>>j&1)) continue;
            for(int i=0;i<n;++i){
                U d=k/step[i]%radix[i];
                if(d<2) continue;
                Move v=split(table.get(),k,i,d);
                if(!v.can || (mode!=FREE && !(v.can>>j&1))) continue;
                const State &a=table[v.lo],&b=table[v.hi];
                U price=a.cost[fee]+b.cost[fee];
                if(mode==BASIC) price=a.raw[j]+b.raw[j];
                if(mode==MORE) price=a.more[j]+b.more[j];
                if(mass+price/2!=goal) continue;
                if(flex){
                    int next=mode==FLEX3?std::max(a.r[j],b.r[j]):std::max(a.e[j],b.e[j]);
                    if(next+(old>=0 && old!=j)!=target) continue;
                }
                int next=mode==FREE?-1:j;
                int no=emit(v.lo,mode,next);
                int yes=emit(v.hi,mode,next);
                Node key{mode==FREE?0:jobs[j],i,no,yes};
                auto it=ids.emplace(key,nodes.size());
                if(it.second) nodes.push_back(key);
                return it.first->second;
            }
        }
        throw std::runtime_error("lost optimal branch");
    }
    void send() {
        U k=count-1;
        const State &s=table[k];
        std::cout<<"{\"states\":"<<count<<",\"mass\":"<<mass<<",\"loss\":[";
        for(int t=0;t<4;++t) std::cout<<(t?",":"")<<s.cost[t];
        std::cout<<"],\"interrupt\":["<<int(s.depth[0])<<","<<int(s.depth[1])<<"],\"menus\":"<<s.open<<",\"root\":[";
        for(int mode=0;mode<=FLEX5;++mode){
            int start=emit(k,mode);
            std::cout<<(mode?",":"")<<start;
        }
        std::cout<<"],\"nodes\":[";
        for(size_t i=0;i<nodes.size();++i){
            auto &v=nodes[i];
            std::cout<<(i?",":"")<<"["<<v[0]<<","<<v[1]<<","<<v[2]<<","<<v[3]<<"]";
        }
        std::cout<<"]}\n"<<std::flush;
    }
};
}

int main(){
    std::ios::sync_with_stdio(false);
    try{
        int n;
        while(std::cin>>n){
            Plan solver(n);
            solver.build();
            solver.send();
        }
    }catch(const std::exception &e){
        std::cerr<<e.what()<<'\n';
        return 2;
    }
}
