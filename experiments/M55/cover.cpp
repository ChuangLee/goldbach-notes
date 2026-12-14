// Exact finite search on the small-prime labels. Output one row per instance.
// Columns y s mode first_t nodes_on_failure then W mod odd primes through y.
#include <algorithm>
#include <array>
#include <cassert>
#include <cstdint>
#include <cstdlib>
#include <iostream>
#include <utility>
#include <vector>

using Word = uint64_t;
struct Row { int a,x; };
using namespace std;

bool prime(int n) {
    for(int p=2;p*p<=n;++p) if(n%p==0) return false;
    return n>=2;
}

vector<int> qs, labels;
long long visits;
template<int K> struct Search {
    using Mask = array<Word,K>;
    vector<vector<Mask>> mask;

    bool dfs(int k,const Mask& u) {
        ++visits;
        int need=0;
        for(auto w:u) need+=__builtin_popcountll(w);
        if(need==0) {
            fill(labels.begin()+k,labels.end(),0);
            return true;
        }
        array<pair<int,int>,64> order;
        for(int i=k;i<int(qs.size());++i) {
            int best=0;
            for(int r=0;r<qs[i];++r) {
                int count=0;
                for(int j=0;j<K;++j) count+=__builtin_popcountll(u[j]&mask[i][r][j]);
                best=max(best,count);
                if(i==k) order[r]={-count,r};
            }
            need-=best;
        }
        if(need>0) return false;
        sort(order.begin(),order.begin()+qs[k]);
        // A subset of an already-tried cover cannot improve the suffix.
        array<Mask,64> seen;
        int nseen=0;
        for(int z=0;z<qs[k];++z) {
            int r=order[z].second;
            Mask next;
            for(int j=0;j<K;++j) next[j]=u[j]&~mask[k][r][j];
            bool discard=false;
            for(int b=0;b<nseen && !discard;++b) {
                Word diff=0;
                for(int j=0;j<K;++j) diff|=seen[b][j]&~next[j];
                if(diff==0) discard=true;
            }
            if(discard) continue;
            seen[nseen++]=next;
            labels[k]=r;
            if(dfs(k+1,next)) return true;
        }
        return false;
    }

    bool solve(int s,const vector<Row>& rows) {
        Mask u{};
        for(int q:qs) {
            mask.emplace_back(q,Mask{});
            for(int r=0;r<q;++r) {
                for(size_t j=0;j<rows.size();++j) {
                    auto [a,x]=rows[j];
                    Word bit=Word(1)<<(j%64);
                    u[j/64]|=bit;
                    if(((3-a)*r+s-x)%q==0 || (a&&(a*r+x)%q==0)) mask.back()[r][j/64]|=bit;
                }
            }
        }
        return dfs(0,u);
    }
};

bool feasible(int s,int mode,int T) {
    vector<Row> rows;
    for(int t=1;t<=T;t+=2) for(int a=0;a<3;++a) {
        if((mode==1 && a)||(mode==2 && !a)) continue;
        if((t+a*s)%3) continue;
        int x=(t+a*s)/3;
        if(a==0&&!prime(x)) continue;
        rows.push_back({a,x});
    }
    visits=0;
    if(rows.size()<=64) return Search<1>().solve(s,rows);
    if(rows.size()<=128) return Search<2>().solve(s,rows);
    if(rows.size()<=192) return Search<3>().solve(s,rows);
    if(rows.size()<=256) return Search<4>().solve(s,rows);
    if(rows.size()<=512) return Search<8>().solve(s,rows);
    if(rows.size()<=1024) return Search<16>().solve(s,rows);
    throw runtime_error("increase bit capacity");
}

int main(int argc,char** argv) {
    // mode 0 joint, 1 edge only, 2 internal only
    for(int j=1;j<argc;++j) {
        int y=atoi(argv[j]);
        if(y<3||y>61||!prime(y)) return 1;
        qs.clear();
        for(int q=3;q<=y;q+=2) if(prime(q)) qs.push_back(q);
        labels.resize(qs.size());
        for(int s:{0,2,-2}) for(int mode:{0,1,2}) {
            int l=0,h=y;
            while(feasible(s,mode,2*h-1)) h*=2;
            while(l+1<h) {
                int m=(l+h)/2;
                if(feasible(s,mode,2*m-1)) l=m;
                else h=m;
            }
            if(feasible(s,mode,2*h-1)) return 2;
            long long nodes=visits;
            if(!feasible(s,mode,2*l-1)) return 3;
            cout<<y<<" "<<s<<" "<<mode<<" "<<2*h-1<<" "<<nodes;
            for(auto r:labels) cout<<" "<<r;
            cout<<endl;
        }
    }
}
