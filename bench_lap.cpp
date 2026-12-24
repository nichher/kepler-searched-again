// invented star: whole DR25 period grid, CPU reference vs both GPU folds, in short pieces (keeps the screen responsive)
#include "src/kfold.h"
#include "src/kfold_cuda.h"
#include <omp.h>
#include <cmath>
#include <cstdio>
#include <cstdlib>
#include <cstring>
#include <vector>
using std::vector;
static vector<float> rd(const char*p){FILE*f=fopen(p,"rb");if(!f)exit(2);fseek(f,0,SEEK_END);long b=ftell(f);rewind(f);vector<float>x(b/4);if(fread(x.data(),4,x.size(),f)!=x.size())exit(2);fclose(f);return x;}
static vector<kf_q> grid(double dur_h,int n_lc,int n_sr,double*step){const double rho=.95,cph=60.0/29.4243814,cpd=cph*24,dc=dur_h*cph*3;
 double lo=fmax((dur_h/24)/.16,.5)*cpd*3,hi=fmin(pow((dur_h/24)/.01696,3),(ceil(n_lc/2.0)-1)/cpd)*cpd*3,ms=4*(1-rho)*dc;*step=fmin((1-rho)*dc,1.0);vector<kf_q>p;
 for(double P=lo;P<=hi;){p.push_back(kf_to_q(P));double dP=fmin(ms/ceil((double)n_sr/P),1.0);if(dP==1.0&&P<ceil(P))P=ceil(P);else P+=dP;}return p;}
int main(int c,char**v){auto C=rd("syn.corr.f32"),W=rd("syn.norm2.f32");int n=C.size();int stride=c>1?atoi(v[1]):1,chunk=c>2?atoi(v[2]):1024;double D[14]={1.5,2,2.5,3,3.5,4.5,5,6,7.5,9,10.5,12,12.5,15};
 double T[3]={0,0,0},K[2]={0,0},mxr=0;long tot=0,badL=0,badS=0,lag=0;double longest=0;
 printf("%d samples, every %dth piece of %d periods, CPU threads %d\n",n,stride,chunk,omp_get_max_threads());
 printf("dur_h periods cpu_s gpu_plain_s gpu_screen_s\n");
 for(double d:D){double st;auto P=grid(d,71427,n,&st);double t[3]={0,0,0};long np=0;
  for(size_t b=0;b<P.size();b+=(size_t)chunk*stride){int m=std::min((size_t)chunk,P.size()-b);np+=m;
   vector<float>a[3],z[3];vector<kf_q>l[3],k[3];for(int i=0;i<3;i++){a[i].resize(m);z[i].resize(m);l[i].resize(m);k[i].resize(m);}
   for(int i=0;i<3;i++){double t0=omp_get_wtime(),ms=0;int r;
    if(!i)r=kf_fold_periods(C.data(),W.data(),n,&P[b],m,kf_to_q(st),3,a[0].data(),l[0].data(),z[0].data(),k[0].data(),0,0,0,0);
    else r=(i==1?kfg_fold_periods:kfg_fold_periods_screen)(C.data(),W.data(),n,&P[b],m,kf_to_q(st),3,a[i].data(),l[i].data(),z[i].data(),k[i].data(),0,0,0,0,&ms);
    if(r){printf("path %d failed\n",i);return 2;}double e=omp_get_wtime()-t0;t[i]+=e;if(i){K[i-1]+=ms/1e3;longest=fmax(longest,e);}}
   for(int j=0;j<m;j++){double q=fmax(fabs(a[1][j]-a[0][j])/fmax(1,fabs(a[0][j])),fabs(z[1][j]-z[0][j])/fmax(1,fabs(z[0][j])));mxr=fmax(mxr,q);badL+=!(q<=2e-5);lag+=l[1][j]!=l[0][j]||k[1][j]!=k[0][j];
    badS+=memcmp(&a[2][j],&a[0][j],4)||memcmp(&z[2][j],&z[0][j],4)||l[2][j]!=l[0][j]||k[2][j]!=k[0][j];}}
  printf("%4.1f %8ld %8.2f %8.2f %8.2f\n",d,np,t[0],t[1],t[2]);fflush(stdout);tot+=np;for(int i=0;i<3;i++)T[i]+=t[i];}
 printf("TOTAL %ld periods: CPU %.1f s, GPU plain %.1f s, GPU screen %.1f s (wall); kernels %.1f / %.1f s; longest GPU call %.2f s\n",tot,T[0],T[1],T[2],K[0],K[1],longest);
 printf("GPU plain beyond 2e-5: %ld (max rel diff %.2g, lags different %ld); GPU screen not bit-identical to CPU: %ld -> %s\n",badL,mxr,lag,badS,badL||badS?"FAIL":"PASS");return badL||badS;}
