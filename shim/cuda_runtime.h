// trial only: names used by the project's CUDA code mapped to AMD HIP
#pragma once
#include <hip/hip_runtime.h>
#include <math.h>
#define cudaError_t hipError_t
#define cudaSuccess hipSuccess
#define cudaGetErrorString hipGetErrorString
#define cudaGetLastError hipGetLastError
#define cudaMalloc hipMalloc
#define cudaFree (void)hipFree
#define cudaMemcpy hipMemcpy
#define cudaMemset hipMemset
#define cudaMemcpyHostToDevice hipMemcpyHostToDevice
#define cudaMemcpyDeviceToHost hipMemcpyDeviceToHost
#define cudaEvent_t hipEvent_t
#define cudaEventCreate hipEventCreate
#define cudaEventRecord(e) hipEventRecord(e)
#define cudaEventSynchronize hipEventSynchronize
#define cudaEventElapsedTime hipEventElapsedTime
#define cudaEventDestroy (void)hipEventDestroy
#define cudaFuncSetAttribute(...) ((void)0)
#define cudaDeviceProp hipDeviceProp_t
#define cudaGetDeviceProperties (void)hipGetDeviceProperties
#define cudaDeviceSynchronize hipDeviceSynchronize
// directed rounding: one step outward from the nearest value is never tighter than CUDA's
static __device__ inline float kr_step(float x, bool up) {
  if (x == 0.0f) return up ? __int_as_float(1) : __int_as_float((int)0x80000001);
  int i = __float_as_int(x); return __int_as_float(((x > 0) == up) ? i + 1 : i - 1); }
#define __fsub_rd(a, b) kr_step((a) - (b), false)
#define __fadd_ru(a, b) kr_step((a) + (b), true)
// 32-lane reductions (wave32)
static __device__ inline int kr_rmax(int v) { for (int s = 16; s; s >>= 1) { int o = __shfl_xor(v, s, 32); v = v > o ? v : o; } return v; }
static __device__ inline int kr_rmin(int v) { for (int s = 16; s; s >>= 1) { int o = __shfl_xor(v, s, 32); v = v < o ? v : o; } return v; }
#define __reduce_max_sync(m, v) kr_rmax(v)
#define __reduce_min_sync(m, v) kr_rmin(v)
