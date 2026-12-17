// Common raw sieve. Keep a true composite only when a factor is exhibited.
// Memory < 5 MiB. Unlike large.cpp this uses least factors only.
#include "blocks.h"
#include <iostream>
using namespace std;
int main(){
    const Factors factors;
    I n;
    int t[4];
    vector<uint16_t> A(B+210),Y(B),Z(210);
    while(cin>>n>>t[0]>>t[1]>>t[2]>>t[3]){
        assert(n>=64 && n<=6000000000ULL && n%2==0);
        I lo=n/3+1,hi=(2*n-1)/3;
        factors.read(lo,min<I>(210,hi-lo+1),Z);
        // Per parameter (5,7),(6,8),(5,8): ordinary rough, ordinary composite,
        // real V,T, rotated V,T, source H_j, H_i, D=[R_i,Z_j].
        I acc[3][9]={};
        I pp=0;
        for(I a=lo;a<=hi;a+=B){
            int len=min<I>(B,hi-a+1);
            int extra=min<I>(210,hi-a+1-len);
            factors.read(a,len+extra,A);
            factors.read(n-(a+len-1),len,Y);
            for(int i=0;i<len;i++){
                int x=A[i], y=Y[len-i-1];
                int r=i+210<len+extra ? A[i+210] : Z[(a+i-lo)%210];
                pp+=!x&&!y;
                for(int q=0;q<3;q++){
                    auto &v=acc[q];
                    int ycut=t[q==1?1:0],xcut=t[q?3:2];
                    if(!y || y>ycut) {
                        v[0]++;
                        v[1]+=y!=0;
                        v[2]+=x>xcut;
                        v[3]+=x>xcut && y!=0;
                        v[4]+=r>xcut;
                        v[5]+=r>xcut && y!=0;
                    }
                    v[6]+=(!x || x>xcut) && !y;
                    v[7]+=(!y || y>ycut) && !x;
                    v[8]+=y>ycut && (!x || x>xcut);
                }
            }
        }
        cout<<n<<' '<<pp;
        for(auto &row:acc)for(I c:row)cout<<' '<<c;
        cout<<'\n';
    }
}
