// Seek a reversal with normalized order three on both arms before factoring the source.
#define REFLECT
#include "inverse.cpp"
int main(int argc,char** argv){
    int depth=argc>1?stoi(argv[1]):5000;
    const Channel left(11),right(-7);
    int seeds=0,passed=0,progressions=0;
    Z trials=0;
    for(int e=32;e<=49;e++) if(e%3)
    for(int c=1;c<e;c+=2)if(gcd(c,e)==1)
    for(int q=101;3*q<=11*c+10*e;q+=2)if(prime(q)){
        int p=4*e+6*c-q;
        if(p<=100 || p==q || !prime(p) || abs(3*p-7*c)>10*e || abs(3*q-11*c)>10*e)continue;
        ++seeds;
        Z u=1;
        while(u%q)u+=12;
        while((u-6)%p)u+=12*q;
        Z step=12*q*p;
        bool legal=false;
        for(int i=0;i<e;i++,u+=step)
            if((3*c*(u/q)-3)%(4*e)==2*e){legal=true;break;}
        if(!legal)continue;
        ++progressions;
        assert((3*c*((u-6)/p)+3)%(4*e)==2*e);
        step*=e;
        while(u<1000000)u+=step;
        for(int j=0;j<depth;j++,u+=step){
            ++trials;
            if(left.jump(q,u/q)!=e || right.jump(p,(u-6)/p)!=e)continue;
            bool ok=true;
            for(int f:{5,7,11,13,17,19,23,29,31}){
                int z=u%f;
                if(z==0 || z==6%f || z==11%f || z==f-1){ok=false;break;}
            }
            if(!ok)continue;
            ++passed;
            cout<<"["<<(3*u-11)/2<<","<<u<<","<<q<<","<<p<<","<<e<<","<<e<<"]\n";
        }
    }
    cerr<<"{\"depth\":"<<depth<<",\"seeds\":"<<seeds<<",\"progressions\":"<<progressions
        <<",\"tested\":"<<trials<<",\"candidates\":"<<passed<<"}\n";
}
