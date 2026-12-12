// Last selected event in each of two colours, on a shifted folded line.
// Same colour always extends. Opposite colour needs distance >= k.
#include <vector>
#include <algorithm>
extern "C" void project(int n, double cap, const int *order, const int *back,
                        const double *a, double *out) {
    std::vector<double> val(n+1,0.);
    std::vector<int> prev(n+1), win(n+1);
    int last[2]={0,0};
    for (int i=0;i<n;i++) {
        int j=order[i], code=back[i], c=code<0;
        int far=win[c?~code:code], near=last[c];
        double v=std::clamp(a[j],0.,cap);
        prev[i+1]=(val[near]>val[far]?near:far);
        val[i+1]=val[prev[i+1]]+v*(2*a[j]-v);
        last[c]=i+1;
        win[i+1]=(val[i+1]>val[win[i]]?i+1:win[i]);
    }
    for (int i=win[n];i;i=prev[i]) {
        int j=order[i-1];
        out[j]=std::clamp(a[j],0.,cap);
    }
}
