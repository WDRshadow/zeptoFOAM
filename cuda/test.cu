#ifdef have_cuda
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

__global__
void memCopy_kernel(int n, int blockSize, char *target, const char *source)
{
    int ii, jj;
    for ( ii = 0; ii < n; ii++ )
    {
        for (jj = 0; jj < blockSize; jj++)
        {
            target[jj+blockSize*ii] = source[jj];
        }
    }
}

void memCopy_wrapper(int n, int blockSize, char *target, const char *source)
{
    memCopy_kernel<<<1, 1>>>(n, blockSize, target, source);
}

// ************************************************************************* //
#endif
