// CUDA smoke test for a rented pod: allocate, run a kernel, copy back, check. Exit 0 when CUDA works.
#include <cstdio>
__global__ void k(float *a, int n) { int i = blockIdx.x * blockDim.x + threadIdx.x; if (i < n) a[i] = 2.0f * i; }
int main() {
  const int n = 1 << 20; float *d = nullptr, *h = new float[n];
  cudaError_t e = cudaMalloc(&d, n * sizeof(float));
  if (e == cudaSuccess) { k<<<(n + 255) / 256, 256>>>(d, n); e = cudaGetLastError(); }
  if (e == cudaSuccess) e = cudaMemcpy(h, d, n * sizeof(float), cudaMemcpyDeviceToHost);
  int bad = 0; if (e == cudaSuccess) for (int i = 0; i < n; i++) bad += h[i] != 2.0f * i;
  cudaDeviceProp p; cudaGetDeviceProperties(&p, 0);
  printf("cuda smoke: %s on %s, %d wrong values\n", cudaGetErrorString(e), p.name, bad);
  return e != cudaSuccess || bad;
}
