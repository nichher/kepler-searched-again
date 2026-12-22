// Shape fits with a joint quadratic baseline (weighted, projected out by an orthonormal basis Q). C twin of search.fits.
#include <math.h>
#include <string.h>
#include <stdlib.h>
#define MX 512
static const double *TU,*TT; static int NR,NU; static double G[7],GWT[7];
void settab(int nr,int nu,const double*U,const double*T,const double*g,const double*gw){NR=nr;NU=nu;TU=U;TT=T;memcpy(G,g,56);memcpy(GWT,gw,56);}
static double A(int k,int i,double u){const double*x=TU+i*NU,*v=TT+(k*NR+i)*NU; if(u>=x[NU-1])return v[NU-1]; if(u<=x[0])return v[0]; int a=0,b=NU-1; while(b-a>1){int m=(a+b)/2; if(x[m]<=u)a=m;else b=m;} return x[b]>x[a]?v[a]+(v[b]-v[a])*(u-x[a])/(x[b]-x[a]):v[a];}
typedef struct{int fam,ir,n;const double*t,*sw;double h,amin,amax;double Q[3][MX],r[MX],c0;double amp;}ctx;
static double ex_(double v){return exp(v<-30?-30:v>30?30:v);}
static double f1(int fam,double x,const double*z){ if(fam==3){double a=fabs(x)/ex_(z[1]);return a<1?1-pow(a,ex_(z[2])):0;} if(fam==4)return x<0?ex_(x/ex_(z[1])):ex_(-x/ex_(z[2])); if(fam==5)return x>0?ex_(-x/ex_(z[1])):0; double q=x/ex_(z[1]);return ex_(-.5*q*q);}
static void model(ctx*c,const double*z,double*m){
  if(c->fam<3){double tE=exp(z[1]),u2=z[2]*z[2]; for(int j=0;j<c->n;j++){double s=0;for(int g=0;g<7;g++){double x=(c->t[j]-z[0]+c->h/2*G[g])/tE;s+=GWT[g]*A(c->fam,c->ir,sqrt(x*x+u2));}m[j]=s/2-1;}}
  else for(int j=0;j<c->n;j++){double s=0;for(int g=0;g<7;g++)s+=GWT[g]*f1(c->fam,c->t[j]-z[0]+c->h/2*G[g],z);m[j]=s/2;} }
static double proj(ctx*c,double*m){for(int j=0;j<c->n;j++)m[j]*=c->sw[j];for(int p=0;p<3;p++){double d=0;for(int j=0;j<c->n;j++)d+=m[j]*c->Q[p][j];for(int j=0;j<c->n;j++)m[j]-=d*c->Q[p][j];}double D=0;for(int j=0;j<c->n;j++)D+=m[j]*m[j];return D;}
static double obj(ctx*c,const double*z){ double m[MX];
  if(c->fam==7){double P=ex_(z[0]),m2[MX];for(int j=0;j<c->n;j++){m[j]=cos(6.283185307*c->t[j]/P);m2[j]=sin(6.283185307*c->t[j]/P);}double D=proj(c,m),D2=proj(c,m2),x=0,N=0,N2=0;for(int j=0;j<c->n;j++){x+=m[j]*m2[j];N+=m[j]*c->r[j];N2+=m2[j]*c->r[j];}double det=D*D2-x*x;if(det<1e-9*D*D2||det<=0)return c->c0;return c->c0-(N*N*D2-2*N*N2*x+N2*N2*D)/det;}
  if(c->fam<3&&fabs(z[1])>20)return 1e30; model(c,z,m); double D=proj(c,m)+1e-300,N=0;for(int j=0;j<c->n;j++)N+=m[j]*c->r[j]; double a=N/D; if(a<c->amin)a=c->amin; if(a>c->amax)a=c->amax; c->amp=a; return c->c0-2*a*N+a*a*D;}
static int init(ctx*c,int fam,int ir,int n,const double*t,const double*y,const double*w,double h,double T,double amin,double amax,double*sw){ if(n>MX)return -1; c->fam=fam;c->ir=ir;c->n=n;c->t=t;c->h=h;c->amin=amin;c->amax=amax;c->sw=sw;
  for(int j=0;j<n;j++){sw[j]=sqrt(w[j]);double x=t[j]/(3*T);c->Q[0][j]=sw[j];c->Q[1][j]=sw[j]*x;c->Q[2][j]=sw[j]*x*x;c->r[j]=y[j]*sw[j];}
  for(int p=0;p<3;p++){for(int rep=0;rep<2;rep++)for(int q=0;q<p;q++){double d=0;for(int j=0;j<n;j++)d+=c->Q[p][j]*c->Q[q][j];for(int j=0;j<n;j++)c->Q[p][j]-=d*c->Q[q][j];}double d=0;for(int j=0;j<n;j++)d+=c->Q[p][j]*c->Q[p][j];d=d>0?1/sqrt(d):0;for(int j=0;j<n;j++)c->Q[p][j]*=d;}
  for(int rep=0;rep<2;rep++)for(int p=0;p<3;p++){double d=0;for(int j=0;j<n;j++)d+=c->r[j]*c->Q[p][j];for(int j=0;j<n;j++)c->r[j]-=d*c->Q[p][j];} c->c0=0;for(int j=0;j<n;j++)c->c0+=c->r[j]*c->r[j]; return 0;}
int scan(int fam,int n,const double*t,const double*y,const double*w,double h,double T,double amin,double amax,int M,const double*pts,double*out){ // pts: ir,t0,lntE,u0
  ctx*c=malloc(sizeof*c);double sw[MX];if(init(c,fam,0,n,t,y,w,h,T,amin,amax,sw)){free(c);return -1;} for(int i=0;i<M;i++){c->ir=(int)pts[4*i];out[i]=obj(c,pts+4*i+1);} free(c);return 0;}
double nmfit(int fam,int ir,int n,const double*t,const double*y,const double*w,double h,double T,double amin,double amax,int d,double*x,const double*dx,int maxf,double*amp){
  ctx*c=malloc(sizeof*c);double sw[MX];if(init(c,fam,ir,n,t,y,w,h,T,amin,amax,sw)){free(c);return 1e30;} double P[4][3]={{0}},F[4];int nf=0;
  for(int i=0;i<=d;i++){memcpy(P[i],x,d*8);if(i)P[i][i-1]+=dx[i-1];F[i]=obj(c,P[i]);nf++;}
  while(nf<maxf){ for(int i=0;i<d;i++)for(int j=0;j<d-i;j++)if(F[j]>F[j+1]){double q=F[j];F[j]=F[j+1];F[j+1]=q;double s[3];memcpy(s,P[j],24);memcpy(P[j],P[j+1],24);memcpy(P[j+1],s,24);}
    if(F[d]-F[0]<1e-3)break; double C[3]={0},R[3],E[3];for(int i=0;i<d;i++)for(int k=0;k<d;k++)C[k]+=P[i][k]/d;
    for(int k=0;k<d;k++)R[k]=2*C[k]-P[d][k]; double fr=obj(c,R);nf++;
    if(fr<F[0]){for(int k=0;k<d;k++)E[k]=3*C[k]-2*P[d][k];double fe=obj(c,E);nf++;if(fe<fr){memcpy(P[d],E,24);F[d]=fe;}else{memcpy(P[d],R,24);F[d]=fr;}}
    else if(fr<F[d-1]){memcpy(P[d],R,24);F[d]=fr;}
    else{double s=fr<F[d]?.5:-.5;for(int k=0;k<d;k++)E[k]=C[k]+s*(C[k]-P[d][k]);double fe=obj(c,E);nf++;if(fe<(fr<F[d]?fr:F[d])){memcpy(P[d],E,24);F[d]=fe;}else for(int i=1;i<=d;i++){for(int k=0;k<d;k++)P[i][k]=P[0][k]+.5*(P[i][k]-P[0][k]);F[i]=obj(c,P[i]);nf++;}}}
  int b=0;for(int i=1;i<=d;i++)if(F[i]<F[b])b=i; memcpy(x,P[b],d*8); obj(c,x);*amp=c->amp; double r=F[b];free(c);return r;}
