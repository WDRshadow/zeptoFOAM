#ifdef HAVE_CUDA
// ************************************************************************* //

#include <cuda.h>
#include <cuda_runtime_api.h>

void add_wrapper(int n, double *x, double *y);

void taylorGreen_wrapper(int n, const double *x, double *p, double *U);

// ************************************************************************* //
#endif
