#pragma once
#include <dlfcn.h>
#include <random>

namespace zerocert {
// The zero-search arithmetic is runtime-selectable; only the small-prime
// blocked BLAS path uses floating-point exact integer accumulation.
inline uint32_t active_prime=31;
inline uint32_t modp(int64_t value){auto r=value%int64_t(active_prime);return uint32_t(r<0?r+active_prime:r);}
inline uint64_t mix64(uint64_t x){x+=0x9e3779b97f4a7c15ull;x=(x^(x>>30))*0xbf58476d1ce4e5b9ull;x=(x^(x>>27))*0x94d049bb133111ebull;return x^(x>>31);}
struct Blas {
 using Gemm=void(*)(int,int,int,int,int,int,double,const double*,int,const double*,int,double,double*,int);
 using SetThreads=void(*)(int);
 void*handle=nullptr;Gemm gemm=nullptr;string name="scalar exact";
 explicit Blas(int threads=1){
  // Prefix work is joined before a terminal BLAS call. Limit that separate
  // backend to the same compute budget (idle pool threads consume no cores).
  auto limit=to_string(max(1,threads));setenv("OPENBLAS_NUM_THREADS",limit.c_str(),1);setenv("VECLIB_MAXIMUM_THREADS",limit.c_str(),1);
  vector<string>paths;if(auto p=getenv("HUR_BLAS_PATH"))paths.push_back(p);
  for(auto p:{"libopenblas.so.0","libopenblas.dylib","/opt/homebrew/opt/openblas/lib/libopenblas.dylib","/usr/local/opt/openblas/lib/libopenblas.dylib","/System/Library/Frameworks/Accelerate.framework/Accelerate","libblas.so.3"})paths.push_back(p);
  for(auto&path:paths){auto h=dlopen(path.c_str(),RTLD_NOW|RTLD_LOCAL);if(!h)continue;for(auto symbol:{"cblas_dgemm","scipy_cblas_dgemm"})if(auto fn=dlsym(h,symbol)){handle=h;gemm=reinterpret_cast<Gemm>(fn);name=path;break;}if(gemm)break;dlclose(h);}
  if(handle)for(auto symbol:{"openblas_set_num_threads","scipy_openblas_set_num_threads"})if(auto fn=dlsym(handle,symbol)){reinterpret_cast<SetThreads>(fn)(max(1,threads));break;}
 }
 void update(int rows,int cols,int depth,const double*l,int lstride,const double*u,int ustride,double*a,int stride)const{
  // Called only at primes <=31; coefficients are <=30, depth <=256. Every product and partial
  // sum is exactly representable in IEEE binary64 (far below 2^53).
  if(gemm)gemm(101,111,111,rows,cols,depth,-1.,l,lstride,u,ustride,1.,a,stride);
  else{
   int workers=rows>=32?internal_workers():1;
   parallel_for(rows,workers,[&](size_t i){
    double*ai=a+i*stride;
    const double*li=l+i*lstride;
    for(int k=0;k<depth;k++){
     double lik=li[k];
     if(lik==0.)continue;
     const double*uk=u+size_t(k)*ustride;
     for(int j=0;j<cols;j++)ai[j]-=lik*uk[j];
    }
   });
  }
 }
};
enum class Sketch { none, rows, columns };
struct Dense {
 uint32_t nr,nc;vector<double>a;
 Dense(uint32_t r,uint32_t c):nr(r),nc(c){check_resources(uint64_t(r)*c*sizeof(double));a.assign(uint64_t(r)*c,0);}
 double&at(uint32_t r,uint32_t c){return a[uint64_t(r)*nc+c];}
};
struct Rank {
 uint32_t value=0,input_rows=0,input_cols=0,rows=0,cols=0;uint64_t seed=0,matrix_hash=0;bool exact=false;
 vector<uint32_t>pivots,pivot_rows,pivot_values,free;
 double seconds=0;
};
inline Rank dense_rank(Dense a,const Blas&blas,uint32_t width=64,uint32_t goal=UINT32_MAX){
 if(width<1||width>256)throw runtime_error("panel width must be 1..256");auto started=Clock::now();Rank out;out.rows=a.nr;out.cols=a.nc;vector<uint32_t>origin(a.nr);iota(origin.begin(),origin.end(),0);Field f{active_prime};
 if(active_prime>31){
  // For large primes, a length-256 BLAS product can exceed 2^53 and round.
  // Use exact modular row reduction instead; no floating-point products.
  uint32_t scanned=0;
  for(uint32_t j=0;j<a.nc&&out.value<a.nr&&out.value<goal;j++){
   scanned=j+1;uint32_t pivot=out.value;
   while(pivot<a.nr&&a.at(pivot,j)==0)pivot++;
   if(pivot==a.nr)continue;
   uint32_t top=out.value;
   if(pivot!=top){for(uint32_t c=0;c<a.nc;c++)swap(a.at(pivot,c),a.at(top,c));swap(origin[pivot],origin[top]);}
   uint32_t coefficient=uint32_t(a.at(top,j));
   out.pivots.push_back(j);out.pivot_rows.push_back(origin[top]);out.pivot_values.push_back(coefficient);
   auto inverse=f.inv(coefficient);
   for(uint32_t c=j;c<a.nc;c++)a.at(top,c)=f.mul(uint32_t(a.at(top,c)),inverse);
   for(uint32_t i=top+1;i<a.nr;i++){
    auto scale=uint32_t(a.at(i,j));if(!scale)continue;
    for(uint32_t c=j;c<a.nc;c++)a.at(i,c)=f.sub(uint32_t(a.at(i,c)),f.mul(scale,uint32_t(a.at(top,c))));
   }
   out.value++;
  }
  vector<uint8_t>pivots(a.nc);for(auto c:out.pivots)pivots[c]=1;
  for(uint32_t c=0;c<a.nc;c++)if(!pivots[c])out.free.push_back(c);
  out.exact=scanned==a.nc||out.value==min(a.nr,a.nc);
  out.seconds=elapsed(started);
  return out;
 }
 check_resources(uint64_t(a.nr)*width*sizeof(double));vector<double>lower(uint64_t(a.nr)*width);auto last=Clock::now();
 uint32_t visited=0;for(uint32_t begin=0;begin<a.nc&&out.value<a.nr&&out.value<goal;begin+=width){check_resources();auto end=min(a.nc,begin+width),base=out.value;fill(lower.begin(),lower.end(),0);uint32_t used=0;
  for(uint32_t col=begin;col<end&&out.value<a.nr&&out.value<goal;col++){visited=col+1;
   uint32_t row=out.value;while(row<a.nr&&a.at(row,col)==0)row++;if(row==a.nr)continue;uint32_t p=out.value;
   if(row!=p){for(uint32_t j=0;j<a.nc;j++)swap(a.at(row,j),a.at(p,j));for(uint32_t j=0;j<used;j++)swap(lower[uint64_t(row)*width+j],lower[uint64_t(p)*width+j]);swap(origin[row],origin[p]);}
   // The panel was reduced eagerly. Apply its previous pivots to this newly
   // selected row's trailing part before normalizing it.
   for(uint32_t t=0;t<used;t++){auto v=uint32_t(lower[uint64_t(p)*width+t]);if(v)for(uint32_t j=end;j<a.nc;j++)a.at(p,j)=modp(int64_t(a.at(p,j))-int64_t(v)*int64_t(a.at(base+t,j)));}
   uint32_t value=a.at(p,col),inverse=f.inv(value);out.pivots.push_back(col);out.pivot_rows.push_back(origin[p]);out.pivot_values.push_back(value);
   for(uint32_t j=col;j<a.nc;j++)a.at(p,j)=f.mul(uint32_t(a.at(p,j)),inverse);
   for(uint32_t i=p+1;i<a.nr;i++){auto v=uint32_t(a.at(i,col));lower[uint64_t(i)*width+used]=v;if(v)for(uint32_t j=col;j<end;j++)a.at(i,j)=f.sub(uint32_t(a.at(i,j)),f.mul(v,uint32_t(a.at(p,j))));}
   out.value++;used++;
  }
  if(used&&end<a.nc&&out.value<a.nr&&out.value<goal){uint32_t r=a.nr-out.value,c=a.nc-end;blas.update(r,c,used,lower.data()+uint64_t(out.value)*width,width,a.a.data()+uint64_t(base)*a.nc+end,a.nc,a.a.data()+uint64_t(out.value)*a.nc+end,a.nc);
   for(uint32_t i=out.value;i<a.nr;i++)for(uint32_t j=end;j<a.nc;j++){auto v=a.at(i,j);if(!isfinite(v)||v!=double(int64_t(v)))throw runtime_error("BLAS result was not an exact integer");a.at(i,j)=modp(int64_t(v));}
  }
  if(elapsed(last)>progress_interval){logline("ZERO_RANK columns="+to_string(end)+"/"+to_string(a.nc)+" pivots="+to_string(out.value),true);last=Clock::now();}
 }
 vector<uint8_t>pivot(a.nc);for(auto p:out.pivots)pivot[p]=1;for(uint32_t c=0;c<a.nc;c++)if(!pivot[c])out.free.push_back(c);out.exact=visited==a.nc||out.value==min(a.nr,a.nc);out.seconds=elapsed(started);return out;
}
inline uint64_t sparse_hash(const vector<vector<Entry>>&a,uint32_t nc){uint64_t h=hash_number(1469598103934665603ull,nc);h=hash_number(h,a.size());for(uint32_t i=0;i<a.size();i++){h=hash_number(h,i);for(auto e:a[i]){h=hash_number(h,uint32_t(e.col));h=hash_number(h,uint32_t(e.value));}}return h;}
inline Rank rank_lower(const vector<vector<Entry>>&a,uint32_t nc,const Blas&blas,Sketch mode,uint64_t seed,bool sparse=false,double oversampling=1.35,uint32_t goal=UINT32_MAX){
 uint32_t nr=a.size(),r=nr,c=nc;Field f{active_prime};
 if(mode==Sketch::rows)r=min<uint64_t>(nr,uint64_t(ceil(nc*oversampling))+16);
 if(mode==Sketch::columns)c=min<uint64_t>(nc,uint64_t(ceil(min(nr,goal)*oversampling))+16);
 if(!r||!c){Rank out;out.input_rows=nr;out.input_cols=nc;out.rows=r;out.cols=c;out.exact=true;out.free.resize(nc);iota(out.free.begin(),out.free.end(),0);return out;}
 Rank out;
 if(sparse){
  auto start=Clock::now();vector<uint32_t>selected_rows,selected_cols;for(uint32_t i=0;i<nr;i++)if(!a[i].empty())selected_rows.push_back(i);selected_cols.resize(nc);iota(selected_cols.begin(),selected_cols.end(),0);out.exact=true;
  if(mode==Sketch::rows&&selected_rows.size()>r){sort(selected_rows.begin(),selected_rows.end(),[&](auto x,auto y){return mix64(seed^x)<mix64(seed^y);});selected_rows.resize(r);out.exact=false;}
  if(mode==Sketch::columns){vector<uint8_t>active(nc);for(auto&row:a)for(auto x:row)active[x.col]=1;selected_cols.clear();for(uint32_t j=0;j<nc;j++)if(active[j])selected_cols.push_back(j);if(selected_cols.size()>c){sort(selected_cols.begin(),selected_cols.end(),[&](auto x,auto y){return mix64(seed^x)<mix64(seed^y);});selected_cols.resize(c);out.exact=false;}sort(selected_cols.begin(),selected_cols.end());}
  stable_sort(selected_rows.begin(),selected_rows.end(),[&](auto x,auto y){return a[x].size()<a[y].size();});vector<vector<Entry>>sample(selected_rows.size());vector<int32_t>map(nc,-1);for(uint32_t j=0;j<selected_cols.size();j++)map[selected_cols[j]]=j;
  for(uint32_t i=0;i<selected_rows.size();i++)for(auto x:a[selected_rows[i]])if(map[x.col]>=0)sample[i].push_back({uint32_t(map[x.col]),uint32_t(x.value)});
  vector<uint32_t>ids(sample.size());iota(ids.begin(),ids.end(),0);Echelon e(f,selected_cols.size(),false);e.eliminate(sample,ids,"zero sampled sparse rank");out.value=e.rows.size();out.rows=sample.size();out.cols=selected_cols.size();for(auto i:e.independent)out.pivot_rows.push_back(selected_rows.at(i));for(uint32_t j=0;j<selected_cols.size();j++)if(e.pivot[j]>=0)out.pivots.push_back(selected_cols[j]);
  if(mode!=Sketch::columns)out.free=e.freecols();out.seconds=elapsed(start);
 }
 else{
  Dense d(r,c);bool row_sketch=r!=nr,col_sketch=c!=nc;uint32_t count=min<uint32_t>(3,row_sketch?r:col_sketch?c:1);
  auto coordinate=[&](uint32_t index,uint32_t branch,uint32_t modulus){auto x=mix64(seed^mix64(uint64_t(index)+uint64_t(branch)*0x9e3779b97f4a7c15ull));return pair<uint32_t,uint32_t>{uint32_t(x%modulus),uint32_t(1+(x>>32)%(active_prime-1))};};
  for(uint32_t i=0;i<nr;i++){if((i&1023)==0)check_resources();for(auto e:a[i]){
   if(e.col>=nc||e.value>=active_prime||!e.value)throw runtime_error("invalid finite-field input matrix");
   for(uint32_t t=0;t<count;t++){auto rr=row_sketch?coordinate(i,t,r):pair<uint32_t,uint32_t>{i,1};auto cc=col_sketch?coordinate(e.col,t,c):pair<uint32_t,uint32_t>{uint32_t(e.col),1};auto value=f.mul(e.value,f.mul(rr.second,cc.second));auto&at=d.at(rr.first,cc.first);at=f.add(uint32_t(at),value);}
  }}
  out=dense_rank(move(d),blas,64,goal);out.exact=out.exact&&!row_sketch&&!col_sketch;
 }
 out.input_rows=nr;out.input_cols=nc;out.seed=seed;out.matrix_hash=sparse_hash(a,nc);
 if(mode==Sketch::rows||mode==Sketch::none){if(out.cols!=nc)throw runtime_error("column-changing sketch cannot supply kernel coordinates");}
 return out;
}
} // namespace zerocert
