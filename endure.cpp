// invented star, GPU search fold repeated for N seconds; every result compared with the CPU reference made first
#include "proj/src/kfold.h"
#include "proj/src/kfold_cuda.h"
#include <omp.h>
#include <unistd.h>
#include <cmath>
#include <cstdio>
#include <cstdlib>
#include <cstring>
#include <vector>
extern "C" int hipMemGetInfo(size_t*,size_t*);
using std::vector;
static vector<float> rd(const char*p){FILE*f=fopen(p,"rb");if(!f)exit(2);fseek(f,0,SEEK_END);long b=ftell(f);rewind(f);vector<float>x(b/4);if(fread(x.data(),4,x.size(),f)!=x.size())exit(2);fclose(f);return x;}
static vector<kf_q> grid(double dur_h,int n_lc,int n_sr,double*step){const double rho=.95,cph=60.0/29.4243814,cpd=cph*24,dc=dur_h*cph*3;
 double lo=fmax((dur_h/24)/.16,.5)*cpd*3,hi=fmin(pow((dur_h/24)/.01696,3),(ceil(n_lc/2.0)-1)/cpd)*cpd*3,ms=4*(1-rho)*dc;*step=fmin((1-rho)*dc,1.0);vector<kf_q>p;
 for(double P=lo;P<=hi;){p.push_back(kf_to_q(P));double dP=fmin(ms/ceil((double)n_sr/P),1.0);if(dP==1.0&&P<ceil(P))P=ceil(P);else P+=dP;}return p;}
static unsigned long long H(unsigned long long h,const void*p,size_t n){auto b=(const unsigned char*)p;for(size_t i=0;i<n;i++){h^=b[i];h*=1099511628211ull;}return h;}
static long rss(){long a,b=0;FILE*f=fopen("/proc/self/statm","r");if(fscanf(f,"%ld %ld",&a,&b)!=2)b=0;fclose(f);return b*sysconf(_SC_PAGESIZE)>>20;}
int main(int c,char**v){double secs=atof(v[1]);auto C=rd("syn.corr.f32"),W=rd("syn.norm2.f32");int n=C.size();double D[14]={1.5,2,2.5,3,3.5,4.5,5,6,7.5,9,10.5,12,12.5,15};
 vector<kf_q>P[14];double st[14];unsigned long long ref[14];double tc=omp_get_wtime();
 auto one=[&](int d,bool gpu,unsigned long long&h){int m=P[d].size();vector<float>a(m),b(m);vector<kf_q>x(m),y(m);double ms;
  int r=gpu?kfg_fold_periods_screen(C.data(),W.data(),n,P[d].data(),m,kf_to_q(st[d]),3,a.data(),x.data(),b.data(),y.data(),0,0,0,0,&ms):kf_fold_periods(C.data(),W.data(),n,P[d].data(),m,kf_to_q(st[d]),3,a.data(),x.data(),b.data(),y.data(),0,0,0,0);
  h=H(H(H(H(1469598103934665603ull,a.data(),m*4),b.data(),m*4),x.data(),m*8),y.data(),m*8);return r;};
 for(int d=0;d<14;d++){P[d]=grid(D[d],71427,n,&st[d]);if(one(d,false,ref[d]))return 2;}
 printf("CPU reference made in %.0f s; loop starts\n",omp_get_wtime()-tc);fflush(stdout);
 double t0=omp_get_wtime();long bad=0,err=0,lo=0;double first=0;while(omp_get_wtime()-t0<secs){double t=omp_get_wtime();for(int d=0;d<14;d++){unsigned long long h=0;if(one(d,true,h))err++;else bad+=h!=ref[d];}
  t=omp_get_wtime()-t;if(!lo++)first=t;size_t f=0,o=0;hipMemGetInfo(&f,&o);if(lo<4||lo%4==0)printf("min %4.1f loop %ld: %.1f s, wrong %ld, errors %ld, program memory %ld MB, GPU free %.2f GB\n",(omp_get_wtime()-t0)/60,lo,t,bad,err,rss(),f/1e9);fflush(stdout);if(err>3)break;}
 printf("ENDURANCE %s: %ld loops, %ld fold results, wrong %ld, errors %ld, first loop %.1f s\n",bad||err?"FAIL":"PASS",lo,lo*14,bad,err,first);return bad||err;}
