// Lower triangle of A diag(d) A' in Fortran order. A is sorted CSC.
extern "C" void gram(int n,int m,const int *ptr,const int *row,const double *a,
                     const double *d,double *out) {
    for (int j=0;j<n;++j) {
        for (int k=ptr[j];k<ptr[j+1];++k) {
            double *col=out+long(row[k])*m;
            double w=d[j]*a[k];
            for (int r=k;r<ptr[j+1];++r) col[row[r]]+=w*a[r];
        }
    }
}
