// Exact raw counts, uint16_t least factor, under 150 MiB at the largest planned N.
// Every input cut is floor(N^a) supplied by integer binary search in real.py.
#include <algorithm>
#include <array>
#include <cassert>
#include <cstdint>
#include <iostream>
#include <vector>
using namespace std;
using Quad=array<int,4>;
using Marks=array<int,6>;

template<class A> void dump(const A& a) {
    cout << '[';
    bool first=true;
    for (auto x:a) {
        if(!first) cout << ',';
        first=false;
        cout << x;
    }
    cout << ']';
}
inline int next210(int x,int l,int h) {
    return x+210<=h ? x+210 : l+(x-l)%210;
}
inline bool accepted(int N,int q,int r) {
    int64_t z=int64_t(q)*q;
    for (int k=0;k<12 && z<=N;k++) z*=r;
    return z>N;
}
struct Problem {int N,q5,q4,q8,hi,thin;};
int main(){
    ios::sync_with_stdio(false);
    vector<Problem> tasks;
    int top=0;
    for(Problem t;cin>>t.N>>t.q5>>t.q4>>t.q8>>t.hi>>t.thin;) {
        assert(64<=t.N && t.N<=100000000 && t.N%2==0);
        top=max(top,t.N);
        tasks.push_back(t);
    }
    vector<uint16_t> f(top+1,0);
    for(int p=2;p*p<=top;p++) if (!f[p])
        for(int j=p*p;j<=top;j+=p) if(!f[j]) f[j]=p;
    for (auto [N,q5,q4,q8,hi,thin]:tasks) {
        int a=N/4+1,b=3*N/4,c=N/3+1,d=(2*N-1)/3;
        vector<Marks> shell(hi+1);
        vector<array<Quad,2>> events(q4+1);
        array<Quad,2> base{};
        array<array<int,32>,2> whole{};
        // [miss, miss1, miss2, C2-in-C, C2-in-C1, C2-in-C2, H1,H2,
        //  PP1,PP2, thin1,thin2] where the final thin band is in I_3.
        array<int,12> aux{};
        for (int n=a;n<=b;n++) {
            const int r=f[n]?f[n]:n;
            const int x=!f[N-n], y=!f[N-next210(n,a,b)];
            int o=0;
            if (r==n) {
                aux[8]+=x;
                aux[9]+=y;
                o=1;
            } else {
                if (q8<r) {
                    if(r<=hi) {
                        auto& row=shell[r];
                        row[0]++; row[2]+=x; row[4]+=y;
                    } else {
                        aux[0]++; aux[1]+=x; aux[2]+=y;
                    }
                }
                int last=0,cnt=0;
                for(int w=n;w>1;) {
                    int q=f[w]?f[w]:w;
                    if(q!=last && q>r && q>q8 && q<=hi && accepted(N,q,r)) {
                        auto& row=shell[q];
                        row[1]++; row[3]+=x; row[5]+=y;
                        cnt++;
                    }
                    w/=q;
                    last=q;
                    o++;
                }
                if (cnt && o==2) { aux[3]+=cnt; aux[4]+=cnt*x; aux[5]+=cnt*y; }
                if (q8<r && r<=hi) {aux[6]+=x;aux[7]+=y;}
            }
            if (c<=n && n<=d) {
                int flag[2]={x,!f[N-next210(n,c,d)]};
                for(int i=0;i<2;i++) if(flag[i]) {
                    whole[i][o]++;
                    if (r>q5) {
                        assert(o<=4);
                        auto& cell=r>q4 ? base[i] : events[r][i];
                        cell[o-1]++;
                        if(r>q4 && r<=thin && o==2) aux[10+i]++;
                    }
                }
            }
        }
        cout << "{\"N\":" << N << ",\"base\":[";
        dump(base[0]);cout << ',';dump(base[1]);
        cout << "],\"events\":[";
        bool first=true;
        for (int q=q4;q>q5;q--) if(!f[q]) {
            if(!first) cout << ',';
            first=false;
            cout << '[' << q << ',';
            dump(events[q][0]); cout << ',';dump(events[q][1]);cout << ']';
        }
        cout << "],\"whole\":["; dump(whole[0]);cout << ',';dump(whole[1]);
        cout << "],\"aux\":";dump(aux);
        cout << ",\"shell\":[";
        first=true;
        for(int q=q8+1;q<=hi;q++) if (shell[q][0]+shell[q][1]) {
            if(!first) cout << ',';
            first=false;
            cout << '[' << q << ',';
            dump(shell[q]);cout << ']';
        }
        cout << "]}\n";
    }
}
