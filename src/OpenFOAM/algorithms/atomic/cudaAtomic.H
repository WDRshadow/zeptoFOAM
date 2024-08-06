/*
 * Copyright 2010 by NVIDIA Corporation. All rights reserved.
 * LICENSE: https://www.apache.org/licenses/LICENSE-2.0
*/

#ifndef __CUDA_ATOMIC__
#define __CUDA_ATOMIC__

__device__ __forceinline__ double atomicMin(double *address, double val);

__device__ __forceinline__ double atomicMax(double *address, double val);

// * * * * * * * * * * * * * CUDA device functions  * * * * * * * * * * * * * //

__device__ __forceinline__
double atomicMin(double *address, double val)
{
    unsigned long long ret = __double_as_longlong(*address);

    while(val < __longlong_as_double(ret))
    {
        unsigned long long old = ret;

        if
        (
            (
                ret = atomicCAS
                (
                    (
                        unsigned long long *)address,
                        old,
                        __double_as_longlong(val)
                )
            ) == old
        )
            break;
    }

    return __longlong_as_double(ret);
}

__device__ __forceinline__
double atomicMax(double *address, double val)
{
    unsigned long long ret = __double_as_longlong(*address);

    while(val > __longlong_as_double(ret))
    {
        unsigned long long old = ret;

        if
        (
            (
                ret = atomicCAS
                (
                    (unsigned long long *)address,
                    old,
                    __double_as_longlong(val)
                )
            ) == old
        )
           break;
    }

    return __longlong_as_double(ret);
}

#endif
