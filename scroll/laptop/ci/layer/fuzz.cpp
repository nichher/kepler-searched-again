#include <atomic>
#include <algorithm>
#include <random>
#include <iostream>
#include "new.hpp"
#include "old.hpp"
#include <vc_reader/thinning.hpp>
namespace N=vc::core::util; namespace T=vcr::thinning;
int main(int c,char**v){ int from=atoi(v[1]),to=atoi(v[2]); size_t slicesSeen=0,cropped=0,tracesSeen=0,passesSeen=0,emptyS=0,imgbad=0;
 for(int seed=from;seed<to;++seed){ std::mt19937 g(seed); auto R=[&](int a,int b){return int(a+g()%(b-a+1));};
  vcr::zarr::OpenedArray A; bool big=seed%40==0;
  for(int a=0;a<3;++a){A.meta.chunks.push_back(big?R(60,130):R(1,34));A.meta.shape.push_back(big?R(100,330):R(1,90));}
  auto C=A.meta.chunks,S=A.meta.shape; int style=R(0,4),miss=R(0,3); int thr=(int[]){1,2,51,128,255}[R(0,4)];
  for(int z=0;z*C[0]<S[0];++z)for(int y=0;y*C[1]<S[1];++y)for(int x=0;x*C[2]<S[2];++x){ if(R(0,3)<miss)continue;
   std::vector<uint8_t> b(A.meta.chunkBytes()); int kind=R(0,5);
   for(int k=0;k<C[0];++k)for(int j=0;j<C[1];++j)for(int i=0;i<C[2];++i){ double Z=z*C[0]+k,Y=y*C[1]+j,X=x*C[2]+i; uint8_t val=0;
     if(kind==0) val=0; else if(style==0) val=g()%5?g():0; else if(style==1) val=255; 
     else if(style==2) val=(std::sin(X*.31+Z*.1)+std::cos(Y*.23+Z*.07)>.6)?255:0; else if(style==3) val=(int(X+Y+Z)%9<4)?thr:thr-1; else val=g()%50==0?255:0;
     b[(k*C[1]+j)*C[2]+i]=val; } A.array->m[{size_t(z),size_t(y),size_t(x)}]=b; }
  std::vector<size_t> shape(S.begin(),S.end()),chs(C.begin(),C.end()); int sparse=R(1,5); size_t budget=(size_t[]){0,200,3000,40000,size_t(-1)}[R(0,4)]; int thr_n=R(1,4); T::PruneParams pr{(double[]){0,2.5,20}[R(0,2)]};
  for(int d=0;d<3;++d){ auto nd=N::NormalGridSliceDirection(d); auto od=oldng::NormalGridSliceDirection(d); auto size=N::normalGridSliceSize(shape,nd);
   for(auto&p:N::planNormalGridSampledChunks(shape,chs,nd,sparse)){ std::vector<int> loc; for(auto&s:p.sampledSlices) if(R(0,9)) loc.push_back(int(s.localSliceIndex)); if(loc.empty())continue;
    std::vector<cv::Mat> im; std::vector<oldng::BinarySliceTarget> tg; for(size_t i=0;i<loc.size();++i) im.push_back(cv::Mat::zeros(size,CV_8U)); for(size_t i=0;i<loc.size();++i) tg.push_back({&im[i],loc[i],false});
    std::array<int,3> vs{int(S[0]),int(S[1]),int(S[2])},cs{int(C[0]),int(C[1]),int(C[2])};
    oldng::fillBinarySliceBatchFromArray(A,od,int(p.sourceChunkIndex),vs,cs,tg,thr_n,uint8_t(thr));
    for(size_t at=0,n=0;at<loc.size();at+=n){ N::BinaryChunkLayer L(A,nd,p.sourceChunkIndex,std::span<const int>(loc).subspan(at),budget,thr_n,uint8_t(thr)); n=L.sliceCount(); ++passesSeen; if(!n||at+n>loc.size()||(n>1&&L.bytes()>budget)){std::cout<<"BAD count seed "<<seed<<"\n";return 1;}
     for(size_t i=0;i<n;++i){ ++slicesSeen; auto&o=im[at+i]; auto part=L.occupied(i); std::vector<uint8_t> full; L.draw(i,{0,0,size.width,size.height},full);
      if(!std::equal(full.begin(),full.end(),o.data)){std::cout<<"BAD image seed "<<seed<<" d "<<d<<"\n";return 1;}
      if(tg[at+i].anyNonZero==part.empty()){std::cout<<"BAD empty seed "<<seed<<"\n";return 1;} if(part.empty()){++emptyS;continue;} if(part.size()!=size)++cropped;
      T::Traces a,b;T::Scratch sa,sb;T::Stats ta,tb; T::trace(o.data,o.rows,o.cols,nullptr,&a,sa,&ta,pr,T::Backend::Cpu,o.step);
      std::vector<uint8_t> img;L.draw(i,part,img);T::trace(img.data(),part.height,part.width,img.data(),&b,sb,&tb,pr); for(auto&t:b)for(auto&q:t){q.x+=part.x;q.y+=part.y;}
      tracesSeen+=a.size(); if(a!=b||ta.seedCount!=tb.seedCount||ta.candidateEvaluations!=tb.candidateEvaluations||ta.traceSteps!=tb.traceSteps||ta.tracesPruned!=tb.tracesPruned){std::cout<<"BAD trace seed "<<seed<<" d "<<d<<"\n";return 1;} } } } }
  // read failure must surface, once, without crashing
  if(!A.array->m.empty()&&seed%5==0){A.array->reads=0;A.array->throwAt=0;std::vector<int>l{0};bool ok=false;try{N::BinaryChunkLayer L(A,N::NormalGridSliceDirection::XY,0,l,size_t(-1),3);}catch(std::runtime_error&){ok=true;}if(!ok){std::cout<<"BAD no throw\n";return 1;}}
 }
 std::cout<<"OK slices "<<slicesSeen<<" cropped "<<cropped<<" empty "<<emptyS<<" passes "<<passesSeen<<" traces "<<tracesSeen<<"\n"; }
