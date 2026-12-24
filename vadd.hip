#include <hip/hip_runtime.h>
#include <cstdio>
#include <vector>
__global__ void vadd(const float*a,const float*b,float*c,int n){int i=blockIdx.x*blockDim.x+threadIdx.x; if(i<n)c[i]=a[i]+b[i];}
__global__ void sum(const float*c,unsigned long long*s,int n){int i=blockIdx.x*blockDim.x+threadIdx.x; if(i<n)atomicAdd(s,(unsigned long long)c[i]);}
#define CK(x) do{hipError_t e=(x);if(e!=hipSuccess){printf("HIP error line %d: %s\n",__LINE__,hipGetErrorString(e));return 1;}}while(0)
int main(){int nd=0;CK(hipGetDeviceCount(&nd));hipDeviceProp_t p;CK(hipGetDeviceProperties(&p,0));size_t fr=0,to=0;CK(hipMemGetInfo(&fr,&to));
 printf("devices %d | %s | %s | %d compute units | clock %d MHz | integrated %d | memory total %.2f GB free %.2f GB\n",nd,p.name,p.gcnArchName,p.multiProcessorCount,p.clockRate/1000,p.integrated,to/1e9,fr/1e9);
 int n=1<<24;std::vector<float>a(n),b(n),c(n);for(int i=0;i<n;i++){a[i]=i%1000;b[i]=i%77;}
 float*da,*db,*dc;unsigned long long*ds,s=0,w=0;CK(hipMalloc(&da,n*4ull));CK(hipMalloc(&db,n*4ull));CK(hipMalloc(&dc,n*4ull));CK(hipMalloc(&ds,8));
 CK(hipMemcpy(da,a.data(),n*4ull,hipMemcpyHostToDevice));CK(hipMemcpy(db,b.data(),n*4ull,hipMemcpyHostToDevice));CK(hipMemset(ds,0,8));
 vadd<<<(n+255)/256,256>>>(da,db,dc,n);CK(hipGetLastError());sum<<<(n+255)/256,256>>>(dc,ds,n);CK(hipGetLastError());
 CK(hipMemcpy(c.data(),dc,n*4ull,hipMemcpyDeviceToHost));CK(hipMemcpy(&s,ds,8,hipMemcpyDeviceToHost));
 int bad=0;for(int i=0;i<n;i++){float e=a[i]+b[i];bad+=c[i]!=e;w+=(unsigned long long)e;}
 printf("vector add of %d numbers: %d wrong; sum GPU %llu CPU %llu -> %s\n",n,bad,s,w,(bad||s!=w)?"FAIL":"PASS");
 hipFree(da);hipFree(db);hipFree(dc);
 size_t g=0;for(size_t m=1;m<=32;m++){void*q=nullptr;if(hipMalloc(&q,m<<30)!=hipSuccess)break;hipError_t e=hipMemset(q,1,m<<30);if(e==hipSuccess)e=hipDeviceSynchronize();hipFree(q);if(e!=hipSuccess)break;g=m;if(m>=6)break;}
 printf("largest single block tried and filled: %zu GB (test stops at 6)\n",g);
 return bad||s!=w;}
