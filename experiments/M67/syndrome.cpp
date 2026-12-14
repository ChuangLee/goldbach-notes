// Four positions, four symbols per position. Compute all reachable omitted parities.
// stdin: n, cutoff, then n rows x y capacity. stdout: summary or a stream of masks.
#include <algorithm>
#include <array>
#include <cstdint>
#include <iostream>
#include <vector>
#include <string>
#include <stdexcept>
using namespace std;
using U = uint64_t;
using B = uint8_t;
constexpr int W=1<<27, INF=55;
int symbol(int x,int y,int pos) { return ((x>>pos)&1)+2*((y>>pos)&1); }
// Three independent columns, and their xor. The last two positions index 9 bits.
int tail(int x,int y) {
    int q=1;
    for(int k=2,stride=1;k<4;k++,stride*=3) {
        int s=symbol(x,y,k);
        q=s==3 ? (q|(q<<stride)|(q<<(2*stride))) : q<<(s*stride);
    }
    return q;
}
int tensor(int j,int q) { return j==3 ? q|(q<<9)|(q<<18) : q<<(9*j); }

void update(B* d,int e) {
    int b=1<<(31-__builtin_clz(unsigned(e)));
    for(int p=0;p<W;p+=2*b)
        for(int i=p;i<p+b;i++) {
            int j=i^e;
            B a=d[i],c=d[j];
            d[i]=min<int>(a,c+1);
            d[j]=min<int>(c,a+1);
        }
}
struct Piece {
    vector<pair<int,int>> columns;
    array<vector<pair<int,U>>,512> buckets;
    array<int,512> low;
    void insert(int j,int sy,U mask,int k) {
        if (j==int(columns.size())) {
            buckets[sy].push_back({k,mask});
            return;
        }
        auto [bit,q]=columns[j];
        insert(j+1,sy,mask,k);
        insert(j+1,sy^q,mask|(U(1)<<bit),k+1);
    }
    void prepare() {
        if(columns.size()>16)throw runtime_error("duplicated words");
        insert(0,0,0,0);
        for(int i=0;i<512;i++) {
            auto& b=buckets[i]; sort(b.begin(),b.end());
            low[i]=b.empty()?INF:b.front().first;
        }
    }
};
struct Slice {
    int init=0;
    vector<int> columns;
    Piece part[4];
    void add(int x,int y,int c) {
        int j=symbol(x,y,1),q=tail(x,y);
        part[j].columns.push_back({int(columns.size()),q});
        columns.push_back(tensor(j,q));
        if(c&1)init^=columns.back();
    }
    vector<pair<int,U>> list(int t,int limit) const {
        vector<pair<int,U>> out;
        int v=t^init;
        for(int r=0;r<512;r++) {
            int z[4]={(v&511)^r,((v>>9)&511)^r,(v>>18)^r,r};
            int b=part[1].low[z[1]],c=part[2].low[z[2]],d=part[3].low[r];
            if(part[0].low[z[0]]+b+c+d>limit)continue;
            for(auto [i,a0]:part[0].buckets[z[0]]) {
                if(i+b+c+d>limit)break;
                for(auto [j,a1]:part[1].buckets[z[1]]) {
                    if(i+j+c+d>limit)break;
                    for(auto [k,a2]:part[2].buckets[z[2]]) {
                        if(i+j+k+d>limit)break;
                        for(auto [l,a3]:part[3].buckets[r]) {
                            if(i+j+k+l>limit)break;
                            out.push_back({i+j+k+l,a0|a1|a2|a3});
                        }
                    }
                }
            }
        }
        sort(out.begin(),out.end());
        return out;
    }
};
// Integer upper envelopes, given as residual magnitudes by the exact Python verifier.
// A set of odd omissions e implies |z_i|<=c_i-e_i and G.z=G.(c-e) mod 2.
struct Bound {
    int64_t base=0,den=0;
    int64_t v[4][64]={};
    bool covers(const array<U,4>& a,int first) const {
        int64_t room=base-den*first;
        for(int j=3;j>=0;j--){
            for(U bits=a[j];bits;bits&=bits-1) {
                room-=v[j][__builtin_ctzll(bits)];
                if(room<0)return true;
            }
        }
        return room<0;
    }
};
struct Proof {
    vector<Bound> prices;
    vector<array<int,3>> index;
    int best[55]={},parity=0;
    U odd[4]={};
    bool learn=false;
    void init() {
        for(int& v:best)if(!(cin>>v) || v<0 || v>1000000)throw runtime_error("bad target");
        int n;
        if(!(cin>>n) || n<0 || n>100000)throw runtime_error("bad count");
        while(n--)read();
    }
    void read() {
        Bound r;
        if(!(cin>>r.den) || r.den<1 || r.den>1000000000)throw runtime_error("bad scale");
        for(auto [j,b,c]:index){
            auto &v=r.v[j][b];
            if(!(cin>>v) || v<0 || v>1000000000 || c>1000000)throw runtime_error("invalid price");
            r.base+=v*c;
        }
        prices.push_back(r);
    }
    void test(int s, const array<U,4>& mask) {
        int p=parity;
        for(int j=0;j<4;j++)p^=__builtin_parityll(mask[j]&odd[j]);
        int first=best[s]+1;
        if((first&1)!=p)++first;
        for(const auto& r:prices)
            if(r.covers(mask,first))return;
        cout<<"? "<<s;
        for(U w:mask)cout<<' '<<w;
        cout<<'\n';
        if(learn) {
            cout.flush();
            int goal;
            if(!(cin>>goal))throw runtime_error("missing reply");
            for(int j=s;j<55;j++)best[j]=max(best[j],goal);
            read();
        }
    }
};
int main(int argc,char**argv) {
    ios::sync_with_stdio(false);
    string mode=argc==2?argv[1]:"summary";
    bool price=mode=="verify" || mode=="learn";
    Proof proof;
    proof.learn=mode=="learn";
    Slice blocks[4];
    int n,limit;
    if(!(cin>>n>>limit) || limit<0 || limit>54 || n<=0 || n>256)return 1;
    bool seen[16][16]={};
    for(int i=0;i<n;i++) {
        int x,y,c;
        if(!(cin>>x>>y>>c) || x<0 || x>15 || y<0 || y>15 || c<1 || seen[x][y])return 1;
        seen[x][y]=true;
        int j=symbol(x,y,0),b=int(blocks[j].columns.size());
        proof.index.push_back({j,b,c});
        if(__builtin_parity(unsigned(x&y))) {
            proof.parity^=c&1;
            proof.odd[j]|=U(1)<<b;
        }
        blocks[j].add(x,y,c);
    }
    if(price)proof.init();
    // d[j][t] is the least number of omitted words in slice j producing t after cancellation.
    array<vector<B>,4> d;
    for(int j=0;j<4;j++) {
        d[j].assign(W,INF);
        d[j][blocks[j].init]=0;
        for(int q:blocks[j].columns)update(d[j].data(),q);
        for(auto &p:blocks[j].part)p.prepare();
    }
    U hist[221]={},count[221]={};
    for(int t=0;t<W;t++) {
        int need=d[0][t]+d[1][t]+d[2][t]+d[3][t];
        hist[need]++;
        if(need>limit)continue;
        vector<pair<int,U>> choices[4];
        for(int j=0;j<4;j++) {
            choices[j]=blocks[j].list(t,limit-need+d[j][t]);
            if(choices[j].empty() || choices[j][0].first!=d[j][t])return 2;
        }
        for(auto [i,a]:choices[0])
          for(auto [j,b]:choices[1]) {
            if(i+j+d[2][t]+d[3][t]>limit)break;
            for(auto [k,c]:choices[2]) {
              if(i+j+k+d[3][t]>limit)break;
              for(auto [l,h]:choices[3]) {
                if(i+j+k+l>limit)break;
                count[i+j+k+l]++;
                if(price)proof.test(i+j+k+l,{a,b,c,h});
              }
            }
          }
    }
    for(int i=0;i<=limit;i++)if(hist[i] || count[i])
        cout<<i<<' '<<hist[i]<<' '<<count[i]<<'\n';
}
