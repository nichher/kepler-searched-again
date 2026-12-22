// C port of lens.py Afs: finite-source magnification with quadratic limb darkening. kind 0=E 1=N 2=P
#include <math.h>
#include <stdlib.h>
#include <string.h>
static double gx[64],gw[64],px[64],pw[64],sn[64],cw[64]; static int NG,NP;
void setgl(int n,const double*x,const double*w,int m,const double*x2,const double*w2){NG=n;NP=m;memcpy(gx,x,n*8);memcpy(gw,w,n*8);
  for(int i=0;i<m;i++){double q=(x2[i]+1)/2;sn[i]=sin(M_PI/2*q);cw[i]=M_PI/2*cos(M_PI/2*q)*w2[i]/2;}}
static double L1=.40,L2=.25;
static double I(double r2){double m=r2<1?sqrt(1-r2):0;return 1-L1*(1-m)-L2*(1-m)*(1-m);}
double Apt(int k,double y){ if(k==2)return (y*y+2)/(y*sqrt(y*y+4)); if(k==1)return y>2?(y*y-2)/(y*sqrt(y*y-4)):0;
  double t=1+y/3>y?1+y/3:y,s=1/sqrt(1+y); for(int i=0;i<40;i++){double a=(t*t*t-y*t*t-1)/(3*t*t-2*y*t),b=(s*s*s+y*s*s-1)/(3*s*s+2*y*s);t-=a;s-=b;if(fabs(a)<1e-14*t&&fabs(b)<1e-14)break;}
  return t/(y*(1+2/(t*t*t)))+s/(y*(1+2/(s*s*s)));}
static double ring(double u,double y,double r){ if(u<1e-12)return y<r?2*M_PI*I(y*y/r/r):0;
  double c=(u*u+y*y-r*r)/(2*u*(y>1e-300?y:1e-300)); if(c>=1)return 0; if(c<-1)c=-1; double pm=acos(c),o=0;
  for(int i=0;i<NP;i++){double q=(u*u+y*y-2*u*y*cos(pm*sn[i]))/(r*r);o+=I(q)*pm*cw[i];} return 2*o;}
static int cmp(const void*a,const void*b){double x=*(double*)a-*(double*)b;return x<0?-1:x>0;}
double Afs(int k,double u,double r){ u=fabs(u); if(r<=0)return Apt(k,u>1e-9?u:1e-9);
  double lo=u-r>0?u-r:0,hi=u+r,b[16]; int n=0; double c[]={fabs(r-u),u,k==1?2.:1.,1.5,2.5,.3,.05,4,8}; b[n++]=lo;b[n++]=hi; for(int i=0;i<9;i++)if(c[i]>lo&&c[i]<hi)b[n++]=c[i];
  qsort(b,n,8,cmp); double t=0;
  for(int i=0;i+1<n;i++)for(int j=0;j<3;j++){double a=b[i]+(b[i+1]-b[i])*j/3,e=b[i]+(b[i+1]-b[i])*(j+1)/3; if(e<=a)continue;
    if(k==1){ if(e<=2)continue; if(a<2)a=2; double ta=acosh(a/2),tb=acosh(e/2); for(int g=0;g<NG;g++){double y=2*cosh((ta+tb)/2+(tb-ta)/2*gx[g]);t+=(tb-ta)/2*gw[g]*(y*y-2)*ring(u,y,r);} }
    else for(int g=0;g<NG;g++){double z=(gx[g]+1)/2,y=a+(e-a)*(1-cos(M_PI*z))/2,w=(e-a)*M_PI/2*sin(M_PI*z)*gw[g]/2;t+=w*y*Apt(k,y)*ring(u,y,r);} }
  return t/(M_PI*(1-L1/3-L2/6)*r*r);}
void Avec(int k,int n,const double*u,double r,double*o){for(int i=0;i<n;i++)o[i]=Afs(k,u[i],r);}
