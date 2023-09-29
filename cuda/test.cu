#ifdef HAVE_CUDA
// ************************************************************************* //

#include "test.cuh"

__global__
void add_kernel(int n, double *x, double *y)
{
    for (int i = 0; i < n; i++)
        y[i] = x[i] + y[i];
}

void add_wrapper(int n, double *x, double *y)
{
    add_kernel<<<1, 1>>>(n, x, y);
}

__global__
void taylorGreen_kernel(int n, const double *x, double *p, double *U)
{
    const double om = 62.8318530717958623199592693708837032318115234375; // (2 * pi / 0.1)
    double xx, yy;
    for ( int ii = 0; ii < n; ii++ )
    {
        xx = x[3*ii+0];
        yy = x[3*ii+1];
        U[3*ii]   =   cos(om * xx) * sin(om * yy);
        U[3*ii+1] = - sin(om * xx) * cos(om * yy);
        U[3*ii+2] =   0.0;
        p[ii]    = - 0.25 * (cos(2.0 * om * xx) + cos(2.0 * om * yy));
    }
}

void taylorGreen_wrapper(int n, const double *x, double *p, double *U)
{
    taylorGreen_kernel<<<1, 1>>>(n, x, p, U);
}

// ************************************************************************* //
#endif
