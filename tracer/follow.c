// least-cost propagation from the seed in a slab (h,w,n): moving one pixel sideways may change depth by up to 2; cost of a voxel c (small ints), slope cost s per depth step. Bucket queue.
#include <stdlib.h>
#include <string.h>
#include <stdint.h>
#define B 4096
int follow(const uint8_t*c,const uint8_t*ok,int h,int w,int n,int si,int sj,int sk,int s,int32_t*T){
  long N=(long)h*w*n; int32_t*nx=malloc(N*4),*pv=malloc(N*4); int32_t*hd=malloc(B*4); if(!nx||!pv||!hd)return 1;
  for(long i=0;i<N;i++){T[i]=0x3fffffff;} for(int i=0;i<B;i++)hd[i]=-1; uint8_t*dn=calloc(N,1);
  long a=((long)si*w+sj)*n+sk; T[a]=0; hd[0]=a; nx[a]=pv[a]=-1; long left=1; int cur=0;
  while(left){ int b=cur&(B-1); int32_t x=hd[b]; if(x<0){cur++;continue;} hd[b]=nx[x]; if(nx[x]>=0)pv[nx[x]]=-1; left--; dn[x]=1; int k=x%n; long p=x/n; int j=p%w,i=p/w; int t=T[x];
    static const int di[4]={1,-1,0,0},dj[4]={0,0,1,-1};
    for(int q=0;q<4;q++){int I=i+di[q],J=j+dj[q]; if(I<0||J<0||I>=h||J>=w||!ok[(long)I*w+J])continue;
      for(int e=-2;e<=2;e++){int K=k+e; if(K<0||K>=n)continue; long y=((long)I*w+J)*n+K; if(dn[y])continue; int u=t+c[y]+s*abs(e); if(u<T[y]){ if(T[y]<0x3fffffff){int bb=T[y]&(B-1); if(pv[y]>=0)nx[pv[y]]=nx[y]; else hd[bb]=nx[y]; if(nx[y]>=0)pv[nx[y]]=pv[y]; left--;}
        T[y]=u; int bb=u&(B-1); nx[y]=hd[bb]; pv[y]=-1; if(hd[bb]>=0)pv[hd[bb]]=y; hd[bb]=y; left++; } } } }
  free(nx);free(pv);free(hd);free(dn);return 0;}
