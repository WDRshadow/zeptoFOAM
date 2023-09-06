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
