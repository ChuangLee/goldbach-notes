// Independent audit for the two frozen samples. No calls into NumPy or the VM.
#include <array>
#include <iostream>
#include <numeric>
#include <vector>
using namespace std;

int main(){
  for(int power: {25,26}){
    const int base=1<<power, maxN=base+128;
    vector<unsigned char> hits(3*maxN/4+1);
    vector<int> primes;
    for(int p=2; p*p<=maxN; ++p){
      bool prime=true;
      for(int q:primes) {
        if(q*q>p) break;
        if(p%q==0){prime=false; break;}
      }
      if(!prime) continue;
      primes.push_back(p);
      if(p>7) for(int i=p;i<(int)hits.size();i+=p) ++hits[i];
    }
    for(int j=1;j<=(power==25?64:32);++j){
      if(power==25 && 1<j && j<33) continue;
      int n=base+2*j;
      if(primes.back()*primes.back()>n) return 2;
      array<int,128> count{};
      const int lo=(n+3)/4, hi=n/2-1;
      for(int first=lo;first<lo+210;++first){
        if(gcd(first,210)!=1 || gcd(n-first,210)!=1) continue;
        int prev=first+(hi-first)/210*210;
        for(int a=first;a<=hi;a+=210){
          int i=hits[a],k=hits[n-a],l=hits[n-prev];
          if(i>7 || k>7 || l>7) return 3;
          ++count[i*8+k];
          ++count[64+i*8+l];
          prev=a;
        }
      }
      cout<<n;
      for(int t:count) cout<<' '<<t;
      cout<<'\n';
    }
  }
}
