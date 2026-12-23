// Single-event matched filter with a joint local quadratic baseline. No detrending happens before this.
#include <math.h>
#include <stdlib.h>
#include <string.h>
// y,w: n grid bins (w=0 gap). K templates, each 2H+1 long (tpl[k*(2H+1)+j]). core[k]: half width (bins) of 95% energy region.
// out per centre: best snr, amplitude, template index. amplitude must be in (0,amax].  minfill: weight fraction in core and in each wing
int search(int n,const double*y,const double*w,int K,int H,const double*tpl,const int*core,double amax,double minfill,
           int kfrom,int kto,float*osnr,float*oamp,int*ok){
  int L=2*H+1; double*x=malloc(L*sizeof(double)); for(int j=0;j<L;j++)x[j]=(j-H)/(double)H;
  for(int c=0;c<n;c++){ osnr[c]=0;oamp[c]=0;ok[c]=-1;
    if(!(w[c]>0)) continue;
    int a=c-H<0?H-c:0,b=c+H>=n?n-1-c+H:2*H; const double*Y=y+c-H,*W=w+c-H;
    double s[5]={0},r[3]={0},yy=0; 
    for(int j=a;j<=b;j++){double v=W[j]; if(v==0)continue; double q=x[j],vy=v*Y[j]; s[0]+=v;s[1]+=v*q;s[2]+=v*q*q;s[3]+=v*q*q*q;s[4]+=v*q*q*q*q;r[0]+=vy;r[1]+=vy*q;r[2]+=vy*q*q;yy+=vy*Y[j];}
    // Cholesky of 3x3
    double l00=s[0]; if(l00<=0)continue; l00=sqrt(l00); double l10=s[1]/l00,l20=s[2]/l00; double d=s[2]-l10*l10; if(d<=1e-9*s[0])continue; double l11=sqrt(d);
    double l21=(s[3]-l20*l10)/l11; d=s[4]-l20*l20-l21*l21; if(d<=1e-9*s[0])continue; double l22=sqrt(d);
    double z0=r[0]/l00,z1=(r[1]-l10*z0)/l11,z2=(r[2]-l20*z0-l21*z1)/l22;
    int lastC=-1; int fillok=0;
    for(int k=kfrom;k<kto;k++){
      if(core[k]!=lastC){ lastC=core[k]; int C=lastC,nc=0,nl=0,nr=0,tc=2*C+1,tw=H-C>2*C?2*C:H-C; if(tw<1)tw=1;
        for(int j=H-C;j<=H+C;j++)nc+=(j>=a&&j<=b&&W[j]>0);
        for(int j=1;j<=tw;j++){int p=H-C-j,q=H+C+j; nl+=(p>=a&&p<=b&&W[p]>0); nr+=(q>=a&&q<=b&&W[q]>0);}
        fillok=(nc>=minfill*tc&&nl>=minfill*tw&&nr>=minfill*tw); }
      if(!fillok)continue;
      const double*g=tpl+(long)k*L; double g0=0,g1=0,g2=0,gg=0,gy=0;
      #pragma GCC ivdep
      for(int j=a;j<=b;j++){double v=W[j]*g[j]; g0+=v;g1+=v*x[j];g2+=v*x[j]*x[j];gg+=v*g[j];gy+=v*Y[j];}
      double u0=g0/l00,u1=(g1-l10*u0)/l11,u2=(g2-l20*u0-l21*u1)/l22, D=gg-u0*u0-u1*u1-u2*u2; if(D<=1e-3*gg||D<=0)continue;
      double N=gy-u0*z0-u1*z1-u2*z2, A=N/D; if(A<=0)continue; double S;
      if(A>amax){ A=amax; S=2*A*N-A*A*D; S=S>0?sqrt(S):0; } else S=N/sqrt(D);
      if(S>osnr[c]){osnr[c]=S;oamp[c]=A;ok[c]=k;}
    } }
  free(x); return 0; }
// signed matched-filter SNR of one template at every centre
int signed_(int n,const double*y,const double*w,int H,const double*g,float*o){ int L=2*H+1;
  for(int c=0;c<n;c++){ o[c]=0; if(!(w[c]>0)||c<H/3||c>n-1-H/3)continue; int a=c-H<0?H-c:0,b=c+H>=n?n-1-c+H:2*H; double M[4][5]={{0}},gg=0,gy=0,x3[3];
    double A[3][5]={{0}}; for(int j=a;j<=b;j++){double v=w[c-H+j]; if(v==0)continue; double x=(j-H)/(double)H,q[3]={1,x,x*x},Y=y[c-H+j]; for(int p=0;p<3;p++){for(int r=0;r<3;r++)A[p][r]+=v*q[p]*q[r];A[p][3]+=v*q[p]*Y;A[p][4]+=v*q[p]*g[j];}gg+=v*g[j]*g[j];gy+=v*g[j]*Y;}
    double B[3][5];memcpy(B,A,sizeof A); int bad=0; for(int p=0;p<3;p++){double d=A[p][p]; if(d<=1e-9*B[0][0]){bad=1;break;} for(int r=p;r<5;r++)A[p][r]/=d; for(int s=0;s<3;s++)if(s!=p){double f=A[s][p];for(int r=p;r<5;r++)A[s][r]-=f*A[p][r];}}
    if(bad)continue; double D=gg,N=gy; for(int p=0;p<3;p++){D-=A[p][4]*B[p][4];N-=A[p][3]*B[p][4];} if(D>1e-3*gg)o[c]=N/sqrt(D);} (void)L; return 0;}
