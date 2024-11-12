/*---------------------------------------------------------------------------*\
-------------------------------------------------------------------------------
    Copyright (C) 2023-2024 CINECA
-------------------------------------------------------------------------------
License
    This file is part of zeptoFOAM.

    zeptoFOAM is free software: you can redistribute it and/or modify
    it under the terms of the GNU General Public License as published by
    the Free Software Foundation, either version 3 of the License, or
    (at your option) any later version.

    zeptoFOAM is distributed in the hope that it will be useful, but
    WITHOUT ANY WARRANTY; without even the implied warranty of MERCHANTABILITY
    or FITNESS FOR A PARTICULAR PURPOSE.  See the GNU General Public License
    for more details.

    You should have received a copy of the GNU General Public License
    along with zeptoFOAM.
    If not, see <http://www.gnu.org/licenses/>.

\*---------------------------------------------------------------------------*/

#ifndef reduction_H
#define reduction_H

template <int blockSize>
__device__
void warpReduce(volatile double* sdata, int tid)
{
    if (blockSize >= 64) sdata[tid] += sdata[tid + 32];
    if (blockSize >= 32) sdata[tid] += sdata[tid + 16];
    if (blockSize >= 16) sdata[tid] += sdata[tid + 8];
    if (blockSize >= 8)  sdata[tid] += sdata[tid + 4];
    if (blockSize >= 4)  sdata[tid] += sdata[tid + 2];
    if (blockSize >= 2)  sdata[tid] += sdata[tid + 1];
}
template <int blockSize>
__device__
void warpReduceMin(volatile double* sdata, int tid)
{
    if (blockSize >= 64) sdata[tid] = min(sdata[tid],sdata[tid + 32]);
    if (blockSize >= 32) sdata[tid] = min(sdata[tid],sdata[tid + 16]);
    if (blockSize >= 16) sdata[tid] = min(sdata[tid],sdata[tid + 8]);
    if (blockSize >= 8)  sdata[tid] = min(sdata[tid],sdata[tid + 4]);
    if (blockSize >= 4)  sdata[tid] = min(sdata[tid],sdata[tid + 2]);
    if (blockSize >= 2)  sdata[tid] = min(sdata[tid],sdata[tid + 1]);
}

template <int blockSize>
__device__
void warpReduceMax(volatile double* sdata, int tid)
{
    if (blockSize >= 64) sdata[tid] = max(sdata[tid],sdata[tid + 32]);
    if (blockSize >= 32) sdata[tid] = max(sdata[tid],sdata[tid + 16]);
    if (blockSize >= 16) sdata[tid] = max(sdata[tid],sdata[tid + 8]);
    if (blockSize >= 8)  sdata[tid] = max(sdata[tid],sdata[tid + 4]);
    if (blockSize >= 4)  sdata[tid] = max(sdata[tid],sdata[tid + 2]);
    if (blockSize >= 2)  sdata[tid] = max(sdata[tid],sdata[tid + 1]);
}
#endif

