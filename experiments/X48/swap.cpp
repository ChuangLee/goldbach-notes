// Exact independent capacities on the original labelled integers.
#include <iostream>
#include <array>
#include <algorithm>
#include <vector>
#include <cstdint>
#include <cassert>
using namespace std;
int main(){
    int N,q4,q5,top=0;
    vector<array<int,3>> tasks;
    while(cin>>N>>q4>>q5) {
        assert(64<=N && N<=100000000 && N%2==0);
        top=max(N,top);
        tasks.push_back({N,q4,q5});
    }
    vector<uint16_t> f(top+1);
    for (int p=2;p*p<=top;p++) if (!f[p])
        for (int j=p*p;j<=top;j+=p) if(!f[j]) f[j]=p;
    for (auto [n,b4,b5]:tasks) {
        for(int mask:{2,30,210,2310}) {
            int P=0,taken4=0,taken5=0;
            vector<array<int,3>> groups(mask);
            vector<array<int,3>> example(mask);
            for(int m=n/3+1;3*m<2*n;m+=1) {
                int p=n-m, res=p%mask;
                if (!f[m]) {
                    if (!f[p]) { P++; groups[res][0]++; example[res][0]=m; }
                    continue;
                }
                int r=f[m];
                if (r<=b5) continue;
                int w=m/r;
                if (!f[w] || f[w/f[w]]) continue;
                if (!f[p]) {
                    taken4+=r>b4; taken5++;
                } else {
                    if(r>b4) { groups[res][1]++; example[res][1]=m; }
                    groups[res][2]++; example[res][2]=m;
                }
            }
            for (int k=1;k<=2;k++) {
                int count=0,full=0,blocked=0,rows=0,x=0,y=0;
                for (int t=0;t<mask;t++) {
                    int a=groups[t][0],b=groups[t][k];
                    if (a>0) {
                        count+=min(a,b);full+=b;blocked+=a>b;rows++;
                        if(!x && b) { x=example[t][0];y=example[t][k]; }
                    }
                }
                cout<<n<<' '<<mask<<' '<< k+3<<' '<<P<<' '<<(k==1?taken4:taken5)
                    <<' '<<count<<' '<<full<<' '<<blocked<<' '<<rows<<' '<<x<<' '<<y<<'\n';
            }
        }
    }
}
