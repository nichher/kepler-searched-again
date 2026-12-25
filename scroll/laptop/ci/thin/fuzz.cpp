// Old against new on random slices of awkward shapes. Every result is compared: output image, traces
// point by point in order, seed list, distance map and all counters, in each way trace() can be called.
// usage: fuzz count seed [huge]      exit 0 = no difference
#include "both.hpp"
#include <algorithm>
#include <cmath>
#include <cstdio>
#include <cstdlib>
#include <random>
#include <vector>
namespace O=vcr_old::thinning; namespace N=vcr::thinning;
static std::mt19937_64 rng;
static int rnd(int a,int b){return a+int(rng()%std::uint64_t(b-a+1));}
struct Img{int h,w;std::vector<std::uint8_t> p;void set(int y,int x,int v=255){if(y>=0&&y<h&&x>=0&&x<w)p[size_t(y)*w+x]=std::uint8_t(v);}};
static void disc(Img& m,int cy,int cx,int r,int v=255){for(int y=cy-r;y<=cy+r;y++)for(int x=cx-r;x<=cx+r;x++)if((y-cy)*(y-cy)+(x-cx)*(x-cx)<=r*r)m.set(y,x,v);}
static void stroke(Img& m,int r){double y=rnd(0,m.h-1),x=rnd(0,m.w-1),a=rnd(0,628)/100.0;const int len=rnd(1,2*(m.h+m.w));
  for(int i=0;i<len;i++){disc(m,int(y),int(x),r);a+=(rnd(0,200)-100)/400.0;y+=std::sin(a);x+=std::cos(a);}}
static void ring(Img& m,int cy,int cx,int r,int t){for(int y=cy-r-t;y<=cy+r+t;y++)for(int x=cx-r-t;x<=cx+r+t;x++){const long d=long(y-cy)*(y-cy)+long(x-cx)*(x-cx);if(d>=long(r)*r&&d<=long(r+t)*(r+t))m.set(y,x);}}
static int dim(){static const int odd[]={1,1,2,3,7,8,9,15,16,17,63,64,65,255,256,257,258,259,511,513,600};const int k=rnd(0,9);
  return k<3?odd[rnd(0,20)]:k<8?rnd(1,120):rnd(1,700);}
static Img make(int kind,bool huge){
  Img m;m.h=dim();m.w=dim();if(huge){m.h=rnd(1500,3200);m.w=rnd(1500,4200);}m.p.assign(size_t(m.h)*m.w,0);
  switch(kind){
    case 0:break;                                                             // empty
    case 1:std::fill(m.p.begin(),m.p.end(),255);break;                         // full
    case 2:for(int i=rnd(1,5);i--;)m.set(rnd(0,m.h-1),rnd(0,m.w-1));break;     // single pixels
    case 3:{static const int d[]={1,5,25,50,75,95,99};const int q=d[rnd(0,6)];for(auto& v:m.p)v=rnd(1,100)<=q?255:0;break;} // noise
    case 4:for(int i=rnd(1,6);i--;)stroke(m,0);break;                          // thin lines
    case 5:for(int i=rnd(1,5);i--;)stroke(m,rnd(1,12));break;                  // thick strokes
    case 6:for(int i=rnd(1,4);i--;)ring(m,rnd(0,m.h),rnd(0,m.w),rnd(1,std::max(2,std::max(m.h,m.w)/2)),rnd(0,9));break; // loops
    case 7:for(int y=0;y<m.h;y++)for(int x=0;x<m.w;x++)if(y<1+kind%2||x<1||y>=m.h-1||x>=m.w-1-rnd(0,1))m.set(y,x);break; // frame on the border
    case 8:disc(m,rnd(0,m.h),rnd(0,m.w),rnd(20,400));break;                    // blob thicker than 255 where it fits
    case 9:{const int per=rnd(2,20),on=rnd(1,per-1);const bool hz=rnd(0,1);for(int y=0;y<m.h;y++)for(int x=0;x<m.w;x++)if((hz?y:x)%per<on)m.set(y,x);break;} // stripes
    case 10:{const int cy=m.h/2+rnd(-5,5),cx=m.w/2+rnd(-5,5);for(int r=rnd(2,9);r<m.h+m.w;r+=rnd(6,30))ring(m,cy,cx,r,rnd(1,10));break;} // wraps
    case 11:for(int i=rnd(1,4);i--;)stroke(m,rnd(0,6));for(auto& v:m.p)if(rnd(1,100)<=3)v=v?0:255;break; // strokes with holes and specks
    case 12:{for(int y=0;y<m.h;y++){int x=rnd(0,m.w);const int L=rnd(1,1400);for(int k=0;k<L;k++)m.set(y,x+k);if(rnd(0,3)==0)for(int k=0;k<rnd(1,600);k++)m.set(y,k);}break;} // long runs, also from the border
    case 13:std::fill(m.p.begin(),m.p.end(),255);for(int i=rnd(1,6);i--;)m.set(rnd(0,m.h-1),rnd(0,m.w-1),0);break; // full with a few holes
    case 14:for(int y=0;y<m.h;y++)for(int x=0;x<m.w;x++)if((x+y)%2)m.set(y,x);break; // checkerboard
  }
  if(rnd(0,3)==0)for(auto& v:m.p)if(v)v=std::uint8_t(rnd(1,255));               // any nonzero is foreground
  return m;
}
template<class A,class B> static bool sameStats(const A& a,const B& b){return a.seedCount==b.seedCount&&a.traceCount==b.traceCount&&a.traceSteps==b.traceSteps&&
  a.candidateEvaluations==b.candidateEvaluations&&a.tracesPruned==b.tracesPruned&&a.tracesKept==b.tracesKept;}
static bool sameTraces(const O::Traces& a,const N::Traces& b){if(a.size()!=b.size())return false;
  for(size_t i=0;i<a.size();i++){if(a[i].size()!=b[i].size())return false;for(size_t k=0;k<a[i].size();k++)if(a[i][k].x!=b[i][k].x||a[i][k].y!=b[i][k].y)return false;}return true;}
int main(int c,char** v){
  const int count=c>1?atoi(v[1]):2000;rng.seed(c>2?atoll(v[2]):1);const int hugeEvery=c>3?atoi(v[3]):0;
  O::Scratch so;N::Scratch sn;O::Traces to;N::Traces tn;size_t calls=0,pixels=0,points=0,kinds[15]={};
  for(int t=0;t<count;t++){
    const int kind=t<15?t:rnd(0,14);const Img m=make(kind,hugeEvery&&t%hugeEvery==hugeEvery-1);const size_t n=m.p.size();kinds[kind]++;pixels+=n;
    auto fail=[&](const char* what){printf("DIFFERENT: case %d kind %d size %dx%d: %s\n",t,kind,m.h,m.w,what);exit(2);};
    { std::vector<std::uint8_t> a(n),b(n);vcr_old::distance::manhattan(m.p.data(),a.data(),{size_t(m.h),size_t(m.w)});vcr::distance::manhattan(m.p.data(),b.data(),{size_t(m.h),size_t(m.w)});if(a!=b)fail("distance"); }
    static const double prunes[]={0,0,2.5,20,1000};
    for(int mode=0;mode<6;mode++){
      const double prune=mode<2?prunes[rnd(0,4)]:mode==2?prunes[rnd(2,4)]:0;O::Stats s1;N::Stats s2;std::vector<std::uint8_t> a,b;
      const int pad=mode==1?rnd(1,9):0;std::vector<std::uint8_t> in(size_t(m.h)*(m.w+pad),mode==1?77:0);
      for(int y=0;y<m.h;y++)std::copy_n(m.p.data()+size_t(y)*m.w,m.w,in.data()+size_t(y)*(m.w+pad));
      switch(mode){
        case 0:a=in;b=in;O::trace(a.data(),m.h,m.w,a.data(),&to,so,&s1,{prune});N::trace(b.data(),m.h,m.w,b.data(),&tn,sn,&s2,{prune});break;   // as the tool calls it: image is input and output
        case 1:a.assign(n,9);b.assign(n,9);O::trace(in.data(),m.h,m.w,a.data(),&to,so,&s1,{prune},O::Backend::Cpu,m.w+pad);N::trace(in.data(),m.h,m.w,b.data(),&tn,sn,&s2,{prune},N::Backend::Cpu,m.w+pad);break; // padded rows, own output
        case 2:O::trace(in.data(),m.h,m.w,nullptr,&to,so,&s1,{prune});N::trace(in.data(),m.h,m.w,nullptr,&tn,sn,&s2,{prune});break;                 // traces only, pruned
        case 3:O::trace(in.data(),m.h,m.w,nullptr,&to,so,&s1);N::trace(in.data(),m.h,m.w,nullptr,&tn,sn,&s2);break;                               // traces only
        case 4:a.assign(n,9);b.assign(n,9);to.clear();tn.clear();O::trace(in.data(),m.h,m.w,a.data(),nullptr,so,&s1);N::trace(in.data(),m.h,m.w,b.data(),nullptr,sn,&s2);break; // image only
        case 5:to.clear();tn.clear();O::trace(in.data(),m.h,m.w,nullptr,nullptr,so,&s1);N::trace(in.data(),m.h,m.w,nullptr,nullptr,sn,&s2);break;   // counters only
      }
      calls++;for(auto& tr:tn)points+=tr.size();
      if(a!=b)fail("output image");if(!sameTraces(to,tn))fail("traces");if(!sameStats(s1,s2))fail("counters");
      if(so.distance!=sn.distance)fail("distance map");
      if(so.seedPoints.size()!=sn.seedPoints.size())fail("seed count");
      for(size_t i=0;i<so.seedPoints.size();i++)if(so.seedPoints[i].x!=sn.seedPoints[i].x||so.seedPoints[i].y!=sn.seedPoints[i].y)fail("seed order");
    }
    if(t%4==0){ // 3D distance, values of any kind
      std::vector<size_t> sh{size_t(rnd(1,9)),size_t(rnd(1,40)),size_t(dim()%300+1)};size_t k=sh[0]*sh[1]*sh[2];std::vector<std::uint8_t> in(k),a(k),b(k);
      const int q=rnd(1,99);for(auto& x:in)x=rnd(1,100)<=q?std::uint8_t(rnd(1,255)):0;
      vcr_old::distance::manhattan(in.data(),a.data(),sh);vcr::distance::manhattan(in.data(),b.data(),sh);if(a!=b)fail("3D distance");
      a=in;vcr::distance::manhattan(a.data(),a.data(),sh);if(a!=b)fail("3D distance in place");
    }
  }
  printf("SAME: %d slices, %zu trace() calls, %.1f Mpixel, %zu trace points; kinds",count,calls,pixels/1e6,points);for(auto k:kinds)printf(" %zu",k);printf("\n");
}
