// Optional Apple Accelerate sparse Cholesky backend for the larger grids.
#include <Accelerate/Accelerate.h>

using Factor = SparseOpaqueFactorization_Double;
extern "C" Factor *factor(int n, long *ptr, int *idx, double *data) {
    SparseAttributes_t attrs{};
    attrs.kind = SparseSymmetric;
    attrs.triangle = SparseLowerTriangle;
    SparseMatrix_Double A{{n, n, ptr, idx, attrs, 1}, data};
    auto *f = new Factor(SparseFactor(SparseFactorizationCholesky, A));
    if (f->status != SparseStatusOK) {
        SparseCleanup(*f);
        delete f;
        return nullptr;
    }
    return f;
}
extern "C" void solve_into(Factor *f, int n, double *x) {
    DenseVector_Double z{n, x};
    SparseSolve(*f, z);
}
extern "C" void dispose_factor(Factor *f) {
    SparseCleanup(*f);
    delete f;
}
