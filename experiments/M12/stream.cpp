// Execute the two integer tapes on odd m. Only store Omega and the positive columns.
#include <algorithm>
#include <cmath>
#include <cstdint>
#include <iostream>
#include <iomanip>
#include <vector>

int main(int argc,char **argv) {
    if (argc!=17 && argc!=18) return 2;
    const long n=std::stol(argv[1]);
    const int gate=std::stoi(argv[2]);
    if (n<16 || n%2 || n>(1L<<31) || gate!=3) return 2;
    int u[10],v[4];
    for (int i=0;i<10;++i) u[i]=std::stoi(argv[i+3]);
    for (int i=0;i<4;++i) v[i]=std::stoi(argv[i+13]);
    const int width=argc==18?std::stoi(argv[17]):0;
    if (width<0 || width>5) return 2;
    std::vector<uint8_t> om(n/2);
    for (long p=3;p<n;p+=2) if (om[p/2]==0) {
        for (long q=p;q<n;q*=p) {
            for (long i=q/2;i<n/2;i+=q) ++om[i];
        }
    }
    const int top=int(std::sqrt(n));
    std::vector<long> pos;
    std::vector<int> weight;
    long neg=0,count=0,P=0,gain=0,sq=0;
    for (long m=3;m<n-1;m+=2) if (om[(n-m)/2]==1) {
        int k=om[m/2];
        int bit=m%3==0;
        const int index=k>6?k-width:k;
        int f=(k>=2 && k<=6+width)? u[index-2+5*bit]:0;
        int y=v[0]+v[1]*bit+v[2]*(1-2*(k%2))+v[3]*f;
        ++count;
        gain+=y;
        sq+=f*f;
        if (k==1) ++P;
        else if (y>0) {
            pos.push_back(m);
            weight.push_back(y);
        } else if (y<0) ++neg;
    }
    double g=std::sqrt(n)*std::log(n)/(8*std::acos(-1.));
    double penalty=(std::abs(v[0])+std::abs(v[1]))*g+std::abs(v[2])*std::sqrt(count)+std::abs(v[3])*std::sqrt(sq);
    std::vector<std::vector<int>> hits(top+1);
    std::vector<double> cost(top+1,g);
    for (int d=1;d<=top;d+=2) {
        for (int j=0;j<int(pos.size());++j) if (pos[j]%d==0) hits[d].push_back(j);
        if (hits[d].empty()) continue;
        long cnt=0;
        for (long m=(d==1?3:d);m<n-1;m+=2*d) cnt+=om[(n-m)/2]==1;
        cost[d]+=cnt;
    }
    double expense=0.;
    std::cout << std::fixed << std::setprecision(3)
              << "{\"N\":" << n << ",\"P\":" << P << ",\"positive\":" << pos.size()
              << ",\"negative\":" << neg << ",\"cover\":[";
    int remaining=int(pos.size());
    while (remaining) {
        int pick=0;
        double best=0.;
        for (int d=1;d<=top;d+=2) {
            long total=0;
            for (int j:hits[d]) total+=weight[j];
            double score=total/cost[d];
            if (score>best) { best=score; pick=d; }
        }
        if (!pick) return 3;
        int amt=0,used=0;
        for (int j:hits[pick]) {
            amt=std::max(amt,weight[j]);
            used+=weight[j]>0;
            weight[j]=0;
        }
        if (remaining<int(pos.size())) std::cout << ",";
        std::cout << "[" << pick << "," << used << "," << amt << "]";
        remaining-=used;
        expense+=amt*cost[pick];
    }
    std::cout << "],\"surplus\":" << gain-penalty-expense << ",\"gain\":" << gain
              << ",\"penalty\":" << penalty << ",\"cost\":" << expense << "}\n";
}
