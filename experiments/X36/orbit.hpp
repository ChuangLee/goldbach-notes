// K=(still active words, already positive words, active with two copies).
// Minimize over the 384 coordinate actions. Keep a map back at replay only.
constexpr U ALL=1u<<16;
using Mask=uint16_t;
using Map=std::array<Mask,ALL>;
struct Position {
    U active,yes,pair;
    Position step(U w,bool label) const {
        U bit=1u<<w;
        return {(label||!(pair&bit))?active&~bit:active,
                label?yes|bit:yes,pair&~bit};
    }
    W index() const { return (W(active)<<32)|(yes<<16)|pair; }
    int width() const { return __builtin_popcount(active)+__builtin_popcount(pair); }
};

struct Symmetry {
    std::vector<Map> transform;
    std::vector<std::vector<Mask>> ties;
    // For each active set list all maps to its smallest image.
    explicit Symmetry(const std::vector<B> &truth):ties(ALL) {
        transform.reserve(384);
        std::array<int,4> bits{1,2,4,8};
        do {
            for(U flip=0;flip<16;flip++) {
                U perm[16];
                for(U i=0;i<16;i++) {
                    U x=flip;
                    for(int j=0;j<4;j++) if(i>>j&1) x^=bits[j];
                    perm[i]=1u<<x;
                }
                U id=transform.size();
                auto &g=transform.emplace_back();
                g[0]=0;
                for(U s=1;s<ALL;s++) g[s]=g[s&(s-1)]|perm[__builtin_ctz(s)];
                for(U s=0;s<ALL;s++) {
                    if(truth[s]!=truth[g[s]]) throw std::runtime_error("non-invariant labels");
                    auto &list=ties[s];
                    if(!list.empty()) {
                        U z=transform[list.front()][s];
                        if(g[s]>z) continue;
                        if(g[s]<z) list.clear();
                    }
                    list.push_back(id);
                }
            }
        } while(std::next_permutation(bits.begin(),bits.end()));
        assert(transform.size()==384);
    }
    U map(Position v) const {
        const auto &t=ties[v.active];
        U chosen=t.front();
        if(t.size()==1) return chosen;
        U best=~0u;
        for(U k:t) {
            const auto &g=transform[k];
            U code=(U(g[v.yes])<<16)|g[v.pair];
            if(code<best) {chosen=k; best=code;}
        }
        return chosen;
    }
    Position apply(Position v,U k) const {
        const auto &g=transform[k];
        return {g[v.active],g[v.yes],g[v.pair]};
    }
};

struct Graph {
    std::vector<B> truth;
    Symmetry group;
    std::unordered_map<W,U> ids;
    std::unordered_map<U,std::array<B,16>> eligibility;
    std::vector<Vertex> rows;
    std::vector<Move> edges;
    U width=0;
    explicit Graph(std::vector<B> labels):truth(std::move(labels)),group(truth) {
        for(B j=0;j<8;j++) rows.push_back({0,0,0,j});
    }
    B live(Position p) const {
        return truth[p.yes]^truth[p.yes|p.active];
    }
    auto allowed(Position v) {
        // One pivotality computation serves every multiplicity and bias.
        auto hit=eligibility.try_emplace((v.active<<16)|v.yes);
        auto &can=hit.first->second;
        if(hit.second) {
            for(U a=v.active;a;a&=a-1) {
                U bit=a&-a,rest=v.active^bit,t=rest;
                B d=0;
                for(;;) {
                    d|=truth[v.yes|t]^truth[v.yes|t|bit];
                    if(!t || d==live(v)) break;
                    t=(t-1)&rest;
                }
                can[__builtin_ctz(bit)]=d;
            }
        }
        return can;
    }
    U visit(Position p) {
        B pending=live(p);
        if(!pending) return truth[p.yes]&7;
        Position v=group.apply(p,group.map(p));
        auto it=ids.find(v.index());
        if(it!=ids.end()) return it->second;
        auto can=allowed(v);
        Move buf[16];
        int m=0;
        for(U a=v.active;a;a&=a-1) {
            int w=__builtin_ctz(a);
            if(!can[w]) continue;
            U lo=visit(v.step(w,false)),hi=visit(v.step(w,true));
            buf[m++]={lo,hi,B(w),can[w]};
        }
        assert(m);
        if(rows.size()>8000000 || edges.size()>78000000)
            throw std::runtime_error("orbit graph exceeds in-memory limits");
        U id=rows.size(),start=edges.size();
        edges.insert(edges.end(),buf,buf+m);
        rows.push_back({start,U(edges.size()),pending,0});
        ids.emplace(v.index(),id);
        return id;
    }
    U locate(Position p,U &t) const {
        if(!live(p)) return truth[p.yes]&7;
        t=group.map(p);
        return ids.at(group.apply(p,t).index());
    }
};
