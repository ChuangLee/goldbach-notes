// Compose the two reflected dyadic trees. Each state records the first
// right event still usable, and the two attainable upper masses. All
// surviving boxes share the lower corner imposed by the data rows.
#include <algorithm>
#include <cmath>
#include <map>
#include <vector>
#include <deque>
#include <utility>
#include <stdexcept>
using std::vector;
struct State { int due; double l,r; };
using List=vector<State>;
struct Node {
    double ll,lr,ul,ur;
    int begin,end;
    std::map<int,List> answers;
};
struct Tree {
    int N,H,k;
    double cap, tol;
    vector<int> a,b;
    vector<Node> nodes;
    long long largest=0;
    double delta(int count) const { return tol>0?tol*std::sqrt(count):-tol; }
    int pos(int x) const {return std::lower_bound(b.begin(),b.end(),x)-b.begin();}
    void push(List& out,const Node& t,int d,double x,double y) {
        if (x+1e-8<t.ll || y+1e-8<t.lr) return;
        out.push_back({d,std::min(x,t.ul),std::min(y,t.ur)});
        if (out.size()>2000000) throw std::length_error("frontier");
    }
    void prune(List& states) {
        std::sort(states.begin(),states.end(),[](State x,State y){
            if(x.due!=y.due) return x.due<y.due;
            if(x.l!=y.l) return x.l>y.l;
            return x.r>y.r;
        });
        // A later deadline can never improve an earlier one.
        std::map<double,double> env;
        size_t m=0;
        for (auto s:states) {
            auto it=env.lower_bound(s.l);
            if(it!=env.end() && it->second>=s.r) continue;
            while(it!=env.begin() && std::prev(it)->second<=s.r)
                env.erase(std::prev(it));
            env[s.l]=s.r;
            states[m++]=s;
        }
        states.resize(m);
        states.shrink_to_fit();
        largest=std::max(largest,(long long)m);
    }
    // For each count on the left retain the largest right count. A new
    // left event overwrites the current deadline, so only a running
    // envelope is needed until that deadline is released.
    void leaf(int x,int y,int due,const Node& t,List& out) {
        auto it=std::lower_bound(a.begin(),a.end(),x);
        int stop=std::min(y,N/2-k+1);
        int len=1+int(std::ceil(t.ul/cap));
        vector<int> free(len,-100000),all;
        free[0]=0;
        all=free;
        std::deque<std::pair<int,vector<int>>> pending;
        int j=t.begin;
        while((it!=a.end() && *it<stop)||j<t.end) {
            if(it!=a.end() && *it<stop && (j==t.end || *it<=b[j])) {
                vector<int> v(len,-100000);
                for (int h=0;h<len;h++) v[std::min(h+1,len-1)]=std::max(v[std::min(h+1,len-1)],all[h]);
                for (int h=0;h<len;h++) all[h]=std::max(all[h],v[h]);
                pending.emplace_back(pos(*it+2*k-1),std::move(v));
                ++it;
            } else {
                while(!pending.empty() && pending.front().first<=j) {
                    for(int h=0;h<len;h++) free[h]=std::max(free[h],pending.front().second[h]);
                    pending.pop_front();
                }
                if(j>=due) for(int h=0;h<len;h++) all[h]=std::max(all[h],++free[h]);
                ++j;
            }
        }
        auto emit=[&](int d,const vector<int>& v){
            for(int h=0;h<len;h++) if(v[h]>=0) push(out,t,std::max({d,due,j}),h*cap,v[h]*cap);
        };
        emit(j,free);
        for(auto& p:pending) emit(p.first,p.second);
    }
    const List& solve(int id,int x,int y,int due) {
        Node& t=nodes[id];
        due=std::max(due,t.begin);
        auto [it,fresh]=t.answers.try_emplace(due);
        auto& out=it->second;
        if(!fresh) return out;
        if(y-x==H) leaf(x,y,due,t,out);
        else {
            int m=(x+y)/2;
            for(auto s:solve(id*2,x,m,due))
                for(auto z:solve(id*2+1,m,y,s.due))
                    push(out,t,z.due,s.l+z.l,s.r+z.r);
        }
        prune(out);
        return out;
    }
    void init(int id,int x,int y) {
        Node& t=nodes[id];
        t.begin=pos(x);
        t.end=pos(y);
        int L=std::lower_bound(a.begin(),a.end(),y)-std::lower_bound(a.begin(),a.end(),x);
        int R=t.end-t.begin;
        t.ll=std::max(0.,L-delta(L)); t.ul=L+delta(L);
        t.lr=std::max(0.,R-delta(R)); t.ur=R+delta(R);
        if(y-x>H) {
            int m=(x+y)/2;
            init(id*2,x,m);
            init(id*2+1,m,y);
            t.ll=std::max(t.ll,nodes[id*2].ll+nodes[id*2+1].ll);
            t.lr=std::max(t.lr,nodes[id*2].lr+nodes[id*2+1].lr);
        }
    }
};
extern "C" int frontier(int N,int H,int k,double cap,double tol,int n,const int* p,double* values) {
    Tree t{N,H,k,cap,tol};
    for(int i=0;i<n;i++) if(2*p[i]<N) t.a.push_back(p[i]); else t.b.push_back(N-p[i]);
    std::reverse(t.b.begin(),t.b.end());
    t.nodes.resize(N/H);
    t.init(1,0,N/2);
    try {
        const auto& root=t.solve(1,0,N/2,0);
        double best=-1.;
        for(auto s:root) best=std::max(best,s.l+s.r);
        values[0]=best;
        values[1]=t.largest;
        values[2]=root.size();
        return best>=0 && best+1e-8>=n-t.delta(n);
    } catch (const std::length_error&) {return -1;}
}
