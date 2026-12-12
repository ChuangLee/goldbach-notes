// Two planes over anonymous addresses. A merge emits all cross-pairs as
// rewrites on the other plane. Only newly joined classes emit instructions.
#include <algorithm>
#include <numeric>
#include <vector>
using std::vector;
struct Merge { int left,right,cut; };

struct Plane {
    vector<int> root,tail,next,count;
    vector<Merge> fresh;
    int classes;
    explicit Plane(int m):root(m),tail(m),next(m,-1),count(m,1),classes(m){
        std::iota(root.begin(),root.end(),0);
        tail=root;
    }
    int find(int x){
        while(root[x]!=x) x=root[x]=root[root[x]];
        return x;
    }
    void join(int a,int b){
        a=find(a); b=find(b);
        if(a==b) return;
        if(count[a]<count[b]) std::swap(a,b);
        fresh.push_back({a,b,tail[a]});
        next[tail[a]]=b;
        tail[a]=tail[b];
        root[b]=a;
        count[a]+=count[b];
        --classes;
    }
    void dump(int *dst){
        for(int i=0;i<(int)root.size();i++) dst[i]=find(i);
    }
};

extern "C" int fuse(int n,int rows,const int* seeds,int *sum,int *diff,
                    int limit,long long *history){
    // Use a frozen snapshot of the linked lists at each half-turn.
    Plane a(n*n),b(n*n);
    for(int i=0;i<n;i++) for(int j=0;j<i;j++) a.join(i*n+j,j*n+i);
    for(int i=0;i<rows;i++) a.join(seeds[2*i],seeds[2*i+1]);
    int t=0;
    while(t<limit){
        Plane &p=(t%2?b:a), &q=(t%2?a:b);
        history[3*t]=a.classes;
        history[3*t+1]=b.classes;
        history[3*t+2]=p.fresh.size();
        ++t;
        if(p.fresh.empty()) break;
        // Undo list concatenations in reverse insertion order to read
        // the two exact input components. Then restore all links.
        for(int j=(int)p.fresh.size()-1;j>=0;--j){
            auto [x,y,cut]=p.fresh[j];
            p.next[cut]=-1;
            for(int i=x;i!=-1;i=p.next[i]){
                int u=i/n,v=i%n;
                for(int h=y;h!=-1;h=p.next[h]){
                    int r=h/n,s=h%n;
                    if(t%2==1){
                        q.join(u*n+r,s*n+v);
                        q.join(r*n+u,v*n+s);
                    } else {
                        q.join(u*n+s,r*n+v);
                    }
                }
            }
        }
        for(auto e:p.fresh) p.next[e.cut]=e.right;
        p.fresh.clear();
    }
    a.dump(sum);
    b.dump(diff);
    return t;
}
