// Independent pass on the winning progression. Enumerate ordinary p, not CRT rows.
// Strong tests in the first 12 prime bases suffice here (Sorenson and Webster).
#include <cstdint>
#include <vector>
#include <iostream>
using namespace std;
using U = uint64_t;
using Wide = __uint128_t;
constexpr U first=2305843363356679508ULL, step=601681470390ULL;
constexpr U upper=2795935116574469638ULL, R=2660;
constexpr U bases[]={2,3,5,7,11,13,17,19,23,29,31,37};

U mul(U a,U b,U n) { return Wide(a)*b%n; }
bool prime(U n) {
    if(n<2) return false;
    for(U p:bases) if(n%p==0) return n==p;
    int s=__builtin_ctzll(n-1);
    U d=(n-1)>>s;
    for(U b:bases) {
        U v=1;
        for(U j=d;j;j>>=1) {
            if(j&1) v=mul(v,b,n);
            b=mul(b,b,n);
        }
        if(v==1||v==n-1) continue;
        for(int i=1;i<s && v!=n-1;++i) v=mul(v,v,n);
        if(v!=n-1) return false;
    }
    return true;
}

int main() {
    vector<U> edge;
    for(U p=2;p<=R;++p) {
        bool ok=true;
        for(U d=2;d*d<=p;++d) if(p%d==0) ok=false;
        for(U q:bases) if(step%q==0 && (first-p)%q==0) ok=false;
        if(ok) edge.push_back(p);
    }
    U all=0,passed=0,won=0;
    for(U n=first;n<upper;n+=step) {
        ++all;
        bool free=true;
        for(U x:edge) if(prime(n-x)) { free=false; break; }
        if(!free) continue;
        ++passed;
        for(U p=(n-3*R+2)/3;p<=(n+3*R)/3;++p)
            if(prime(p)&&prime(n-p)) { free=false;break; }
        if(free) {
            ++won;
            cout<<n<<"\n";
        }
    }
    cout<<"edge_targets "<<edge.size()<<" all "<<all<<" edge_pass "<<passed<<" joint_pass "<<won<<endl;
}
