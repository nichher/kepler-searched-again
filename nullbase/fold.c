#include <math.h>
#include <stdlib.h>
#include <string.h>
/* For each period P (in bin units) fold N(X) and W into m=ceil(P) phase bins using floor(i mod P),
   then circular box sums over D consecutive phase bins for each D in durs; stat = sN/sqrt(sW) where
   number of contributing events >=3 (approx: sW >= 3*D*0.5). Returns max stat over all P,D; best P,D. */
void foldmax(const double*X,const double*W,const int*idx,int n,const double*Ps,int nP,const int*durs,int nD,
             double minw_frac,double*out){
  int mmax=0; for(int k=0;k<nP;k++){int m=(int)ceil(Ps[k]); if(m>mmax)mmax=m;}
  double*sN=malloc(sizeof(double)*(mmax+64)); double*sW=malloc(sizeof(double)*(mmax+64));
  double best=-1e30,bp=0,bd=0,bph=0;
  for(int k=0;k<nP;k++){
    double P=Ps[k]; int m=(int)ceil(P);
    memset(sN,0,sizeof(double)*(m+64)); memset(sW,0,sizeof(double)*(m+64));
    double iP=1.0/P; for(int i=0;i<n;i++){ double fi=(double)idx[i]; double ph=fi-P*floor(fi*iP); int j=(int)ph; if(j>=m) j=m-1; if(j<0) j=0; sN[j]+=X[i]; sW[j]+=W[i]; }
    for(int d=0;d<nD;d++){
      int D=durs[d]; if(D>=m) continue;
      double a=0,b=0; for(int j=0;j<D;j++){a+=sN[j];b+=sW[j];}
      double ncy=(double)idx[n-1]/P; double minw=minw_frac*D*fmin(ncy,3.0);
      for(int j=0;j<m;j++){
        if(b>=minw && b>0){ double v=a/sqrt(b); if(v>best){best=v;bp=P;bd=D;bph=j;} }
        int jo=j, ji=(j+D)%m; a+=sN[ji]-sN[jo]; b+=sW[ji]-sW[jo];
      }
    }
  }
  out[0]=best;out[1]=bp;out[2]=bd;out[3]=bph; free(sN);free(sW);
}
