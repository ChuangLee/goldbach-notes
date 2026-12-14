// Independent lower bound and policy validator. States are visited in reverse.
// No conditional probabilities. Union Boolean derivatives over two restrictions.
// A common adversary rules out all submenus unable to follow a shortest move.
#include <algorithm>
#include <array>
#include <cassert>
#include <cstdint>
#include <iostream>
#include <vector>

using U=uint32_t;
struct Check {
    U loss, deny[5], impossible;
    uint16_t essential[5];
};

int job(int q) {
    switch(q) {
        case 0: return -1;
        case 1: return 0;
        case 2: return 1;
        case 3: return 2;
        case 5: return 3;
        case 6: return 4;
        default: assert(false); return -99;
    }
}

int main(){
    std::ios::sync_with_stdio(false);
    int n;
    assert(std::cin>>n && 1<=n && n<=16);
    unsigned c[16],radix[16],offset[16],stride[16];
    U length=1,bits=0;
    for(int i=0;i<n;i++){
        assert(std::cin>>c[i] && c[i] && c[i]<=18);
        stride[i]=length;
        length*=(radix[i]=2+c[i]);
        offset[i]=bits;
        bits+=c[i];
    }
    assert(length<=16000000 && bits<=20);
    std::vector<U> code(1<<n);
    for(U &x:code) assert(std::cin>>x && x<32);
    U absent[5]={};
    for(int j=0;j<5;j++)
        for(int m=0;m<32;m++)
            if(!(m>>j&1)) absent[j]|=1u<<m;
    std::vector<Check> tab(length);
    for(U k=length;k-->0;){
        Check &s=tab[k];
        U left=0,sure=0;
        U unknown=0,digit[16];
        for(int i=0;i<n;i++){
            U d=digit[i]=(k/stride[i])%radix[i];
            if(d==c[i]+1) sure|=1u<<i;
            if(d<c[i]){
                left+=c[i]-d;
                unknown|=1u<<i;
            }
        }
        if(!unknown) continue;
        int o=__builtin_ctz(unknown);
        if((unknown&(unknown-1))==0){
            U diff=code[sure]^code[sure|unknown];
            for(int j=0;j<5;j++)
                if(diff>>j&1) s.essential[j]=unknown;
        }else{
            // Condition on a different letter. For the first letter use the
            // second; for all others the first suffices.
            int p=__builtin_ctz(unknown&(unknown-1));
            U a=k+(c[o]-digit[o])*stride[o],b=k+(c[p]-digit[p])*stride[p];
            for(int j=0;j<5;j++){
                U all=tab[a].essential[j]|tab[a+stride[o]].essential[j];
                U rest=tab[b].essential[j]|tab[b+stride[p]].essential[j];
                s.essential[j]=all|((1u<<o)&rest);
            }
        }
        U active=0;
        for(int j=0;j<5;j++) active|=s.essential[j];
        if(!active) continue;
        U optimum=~0u,score[16],positive[16];
        for(U t=active;t;t&=t-1){
            int i=__builtin_ctz(t);
            U rem=c[i]-digit[i];
            positive[i]=k+(rem+1)*stride[i];
            score[i]=tab[k+stride[i]].loss+(tab[positive[i]].loss<<(rem-1));
            optimum=std::min(optimum,score[i]);
        }
        s.loss=optimum+(1u<<left);
        s.impossible=~0u;
        for(int j=0;j<5;j++){
            if(!s.essential[j])continue;
            U failure=~0u;
            for(U t=s.essential[j];t;t&=t-1){
                int i=__builtin_ctz(t);
                if(score[i]==optimum)
                    failure&=tab[k+stride[i]].deny[j]|tab[positive[i]].deny[j];
            }
            s.deny[j]=failure;
            s.impossible&=failure|absent[j];
        }
        for(int j=0;j<5;j++) if(!s.essential[j]) s.deny[j]=s.impossible;
    }
    std::cout<<tab[0].loss<<" "<<~tab[0].impossible<<" "<<length<<"\n";
    int roots[6];
    for(int &r:roots) assert(std::cin>>r);
    int count;
    assert(std::cin>>count && count>0);
    std::vector<std::array<int,4>> nodes(count);
    for(auto &r:nodes) for(int &x:r) assert(std::cin>>x);
    std::vector<bool> seen(count);
    U sum[6]={},mismatch[6]={},plus[6]={},minus[6]={};
    int first[6]={-1,-1,-1,-1,-1,-1};
    for(U conf=0;conf<(1u<<bits);conf++){
        U label=0;
        for(int i=0;i<n;i++) if((conf>>offset[i])&((1u<<c[i])-1)) label|=1u<<i;
        std::vector<int> base;
        for(int mode=0;mode<6;mode++){
            int id=roots[mode],old=-1;
            U k=0;
            std::vector<int> order;
            while(id>=0){
                assert(id<count && order.size()<bits);
                seen[id]=true;
                auto [q,i,no,yes]=nodes[id];
                assert(0<=i && i<n && no<id && yes<id);
                U d=k/stride[i]%radix[i];
                assert(d<c[i]);
                int j=job(q);
                if(!mode) assert(j<0);
                else {
                    assert(j>=0 && tab[k].essential[j]>>i&1);
                    if(mode==1 || mode==4) assert(j<3);
                    // This particular suite claims zero interruptions for
                    // both flexible menus. Check that on every single path.
                    if(old>=0 && tab[k].essential[old]) assert(j==old);
                    if(mode==3) {
                        int target=-1;
                        for(int r:{0,4,2,1}) if(tab[k].essential[r]){target=r;break;}
                        assert(target==j);
                    }
                    old=j;
                }
                U bit=offset[i]+d;
                order.push_back(bit);
                bool ok=conf>>bit&1;
                id=ok?yes:no;
                k+=stride[i]*(ok?c[i]+1-d:1);
            }
            assert((-1-id)==int(code[label]&7));
            for(U v:tab[k].essential) assert(!v);
            sum[mode]+=order.size();
            if(!mode) base=order;
            if(order!=base){
                mismatch[mode]++;
                plus[mode]+=order.size()>base.size();
                minus[mode]+=order.size()<base.size();
                if(first[mode]<0) first[mode]=int(conf);
            }
        }
    }
    assert(std::count(seen.begin(),seen.end(),true)==count);
    for(int i=0;i<6;i++)
        std::cout<<sum[i]<<" "<<mismatch[i]<<" "<<plus[i]<<" "<<minus[i]<<" "<<first[i]<<"\n";
}
