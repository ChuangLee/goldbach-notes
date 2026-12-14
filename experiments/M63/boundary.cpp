/* Search only. The integer witnesses are independently verified in verify.py.
   Each column is a prime p. The row sets of its different choices are disjoint.
   Input is zero-based row indices grouped by (column, allowed N residue). */
#include <algorithm>
#include <cassert>
#include <iostream>
#include <numeric>
#include <random>
#include <vector>
using namespace std;

struct Group {
    int col, residue;
    vector<int> rows;
};
int n,m;
vector<Group> groups;
vector<vector<int>> column, incident;

void dual(int budget) {
    // At a maximum in each column, multiplicity minus one is a subgradient.
    vector<int> w(n,1024), count(n);
    for(int it=0; it<budget; ++it) {
        fill(count.begin(),count.end(),0);
        int slack=-accumulate(w.begin(),w.end(),0);
        for(auto &choices:column) {
            int best=-1, pick=-1;
            for(int j:choices) {
                int s=0;
                for(int i:groups[j].rows) s+=w[i];
                if(s>best) best=s,pick=j;
            }
            slack+=best;
            for(int i:groups[pick].rows) ++count[i];
        }
        if(slack<0) {
            cout<<"dual "<<it<<' '<<slack<<'\n';
            for(int a:w) cout<<a<<' ';
            cout<<'\n';
            return;
        }
        int step=max(1,128/(1+it/100));
        for(int i=0;i<n;++i) w[i]=max(0,w[i]+step*(1-count[i]));
    }
    cout<<"unresolved\n";
}

void primal(int budget,unsigned seed) {
    mt19937 gen(seed);
    vector<int> use(m,-1), count(n), weight(n,20), gaps(n), tabu(m,-1);
    iota(gaps.begin(),gaps.end(),0);
    vector<int> pos=gaps;
    auto replace=[&](int j,int t) {
        int p=groups[j].col;
        if(use[p]>=0) for(int i:groups[use[p]].rows) {
            if(--count[i]==0) pos[i]=int(gaps.size()),gaps.push_back(i);
        }
        use[p]=j;
        tabu[p]=t+3+int(gen()%6);
        for(int i:groups[j].rows) if(count[i]++==0) {
            pos[gaps.back()]=pos[i];
            gaps[pos[i]]=gaps.back();
            gaps.pop_back();
        }
    };
    int best=n;
    for(int t=0;t<budget;++t) {
        best=min(best,int(gaps.size()));
        if(gaps.empty()) {
            cout<<"primal "<<t<<'\n';
            for(int j:use) cout<<(j<0?14:groups[j].residue)<<' ';
            cout<<'\n';
            return;
        }
        int maxscore=-1000000000,pick=-1,tied=0;
        unsigned start=gen()%gaps.size();
        int samples=min(4,int(gaps.size()));
        for(int k=0;k<samples;++k)
        for(int j:incident[gaps[(start+k)%gaps.size()]]) {
            int p=groups[j].col,score=0;
            if(tabu[p]>t) continue;
            for(int i:groups[j].rows) if(!count[i]) score+=weight[i];
            if(use[p]>=0) for(int i:groups[use[p]].rows) if(count[i]==1) score-=weight[i];
            if(score>maxscore) maxscore=score,pick=j,tied=1;
            else if(score==maxscore && gen()%(++tied)==0) pick=j;
        }
        assert(pick>=0);
        if(maxscore<=0) for(int i:gaps) weight[i]+=1;
        if(t%1000==999) for(int &a:weight) a=10+a/2;
        if(maxscore>=0 || gen()%32==0) replace(pick,t);
    }
    cout<<"unresolved "<<best<<'\n';
}

int main() {
    int mode,budget,seed;
    cin>>mode>>budget>>seed>>n>>m;
    column.resize(m); incident.resize(n);
    int col,a,k;
    while(cin>>col>>a>>k) {
        int j=int(groups.size());
        column[col].push_back(j);
        groups.push_back({col,a,vector<int>(k)});
        for(int &i:groups.back().rows) cin>>i,incident[i].push_back(j);
    }
    if(mode==0) primal(budget,seed);
    else dual(budget);
}
