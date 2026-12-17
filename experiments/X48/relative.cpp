// Three readings on the same y. The unfiltered denominator is added after
// the first observed failure in color-plan. The symbol zero counts as +1.
#include <array>
#include <cassert>
#include <cstdint>
#include <iostream>
#include <vector>
#include <algorithm>
using namespace std;
int main(){
    int top=0,n,a,b;
    vector<array<int,3>> tasks;
    while(cin>>n>>a>>b){assert(64<=n && n<=100000000 && !(n%2));top=max(top,n);tasks.push_back({n,a,b});}
    vector<uint16_t> f(top+1);
    for (int p=2;p*p<=top;p++) if (!f[p])
        for(int j=p*p;j<=top;j+=p) if(!f[j])f[j]=p;
    constexpr int P=257;
    int sign[2*P];
    fill_n(sign,2*P,-1);
    for(int t=0;t<P;t++)sign[t*t%P]=sign[P+t*t%P]=1;
    for(auto [N,bx,by]:tasks){
        int counts[3][4]={},marks[3][P]={};
        int lo=N/3+1,hi=(2*N-1)/3;
        for(int y=lo;y<=hi;y++){
            if(f[y] && f[y]<=by)continue;
            int x=N-y;
            int alt=x+210<=hi?x+210:lo+(x-lo)%210;
            int ok[3]={1,f[x]>bx,f[alt]>bx};
            int s[4]={},k=0;
            for(int r=y;r>1;){
                int q=f[r]?f[r]:r;
                assert(k<4);
                s[k++]=q%P;r/=q;
            }
            for(int i=0;i<3;i++) if(ok[i]) {
                counts[i][k-1]++;
                if(k==1)continue;
                for(int t=0;t<P;t++) {
                    int v=sign[s[0]+t]+sign[s[1]+t]+(k>2?sign[s[2]+t]:0)+(k>3?sign[s[3]+t]:0);
                    marks[i][t]+=v%3==0;
                }
            }
        }
        cout<<N;
        for(int i=0;i<3;i++){
            for(int j:counts[i])cout<<' '<<j;
            for(int j:marks[i])cout<<' '<<j;
        }
        cout<<'\n';
    }
}
