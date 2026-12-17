#pragma once
#include <vector>
#include <cstdint>
#include <algorithm>
#include <cassert>
using I=uint64_t;
constexpr int B=1<<18;

struct Factors {
    std::vector<int> primes;
    Factors(){
        std::vector<char> notprime(65536);
        for(int p=2;p<65536;p++) if(!notprime[p]){
            primes.push_back(p);
            if(p<=255)for(int j=p*p;j<65536;j+=p)notprime[j]=1;
        }
    }
    // Zero means prime in our middle-third blocks, all of whose entries exceed 1.
    void read(I lo,int len,std::vector<uint16_t>& f) const {
        assert(lo>=2 && lo+len<=(I(1)<<32) && size_t(len)<=f.size());
        std::fill_n(f.begin(),len,0);
        for(I p:primes){
            if(p*p>=lo+len)break;
            I first=std::max(p*p,((lo+p-1)/p)*p);
            for(int i=int(first-lo);i<len;i+=int(p)) if (!f[i])f[i]=p;
        }
    }
};
