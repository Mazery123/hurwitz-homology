#pragma once
#include "platform.hpp"
#include "words.hpp"
#include "progress.hpp"
#include "sparse_frontier.hpp"
struct WordTerm{uint64_t word;int32_t value;};
using Product=vector<WordTerm>;
class Shuffle {
 unordered_map<WideKey,unique_ptr<Product>,WideHash> small,large;
 array<array<vector<unique_ptr<Product>>,33>,33> direct;
 size_t large_entries=0,limit;
 const Product* rec(uint64_t a,int r,uint64_t b,int s){
  WideKey key{word_offsets[r]+a,word_offsets[s]+b};
  auto &cache=(r+s<=4)?small:large;
  unique_ptr<Product>*slot=nullptr;
  if(pw[r+s]<=65536||((r==1||s==1)&&pw[r+s]<=262144)){
   auto&table=direct[r][s];if(table.empty())table.resize(pw[r+s]);slot=&table[a*pw[s]+b];if(*slot)return slot->get();
  }else{auto it=cache.find(key);if(it!=cache.end())return it->second.get();}
  auto out=make_unique<Product>();
  if(!r)out->push_back({b,1});
  else if(!s)out->push_back({a,1});
  else if(s==1){
   out->reserve(r+1);
   for(int k=0;k<=r;k++){
    uint64_t prefix=a/pw[r-k],suffix=a%pw[r-k];
    uint64_t w=prefix*pw[r-k+1]+b*pw[r-k]+conjugated[b][r-k][suffix];
    out->push_back({w,(r-k)%2?-1:1});
   }
  }else if(r==1){
   out->reserve(s+1);
   uint32_t current=a;
   for(int k=0;k<=s;k++){
    if(k){int next=(b/pw[s-k])%alphabet;current=rack[next][current];}
    uint64_t prefix=b/pw[s-k],suffix=b%pw[s-k];
    out->push_back({prefix*pw[s-k+1]+current*pw[s-k]+suffix,k%2?-1:1});
   }
  }else{
   int af=a/pw[r-1],bf=b/pw[s-1];
   const Product* l=rec(a%pw[r-1],r-1,b,s);
   const Product* rr=rec(conjugated[bf][r][a],r,b%pw[s-1],s-1);
   out->reserve(l->size()+rr->size());
   uint64_t af_shift=af*pw[r+s-1],bf_shift=bf*pw[r+s-1];
   for(auto x:*l)out->push_back({af_shift+x.word,x.value});
   int sign=r%2?-1:1;
   for(auto x:*rr)out->push_back({bf_shift+x.word,sign*x.value});
  }
  sort(out->begin(),out->end(),[](auto a,auto b){return a.word<b.word;});
  size_t used=0;
  for(auto x:*out){
   if(used&&(*out)[used-1].word==x.word)(*out)[used-1].value+=x.value;
   else (*out)[used++]=x;
  }
  size_t nz=0;for(size_t i=0;i<used;i++)if((*out)[i].value)(*out)[nz++]=(*out)[i];
  out->resize(nz);
  if(r+s>4&&!slot)large_entries+=out->size();
  const Product* ptr=out.get();
  if(slot)*slot=move(out);else cache.emplace(key,move(out));return ptr;
 }
public:
 Shuffle(size_t limit_=1500000):limit(limit_){}
 const Product* get(uint64_t a,int r,uint64_t b,int s){
  if(large_entries>limit){large.clear();large_entries=0;}
  return rec(a,r,b,s);
 }
};
// Workers process several product sectors with the same alphabet. Keep their
// immutable word products across sectors, and invalidate on every new adapter.
inline Shuffle&sector_shuffle(){
 thread_local uint64_t epoch=UINT64_MAX;thread_local unique_ptr<Shuffle>cache;
 if(epoch!=word_tables_epoch){cache=make_unique<Shuffle>();epoch=word_tables_epoch;}
 return *cache;
}
struct Field {
 uint32_t p;
 uint32_t mul(uint32_t a,uint32_t b)const{
#ifdef HUR_PACKED31
  uint32_t x=a*b;x=(x&31u)+(x>>5);return x>=31?x-31:x;
#else
  if(p==31){uint32_t x=a*b;x=(x&31u)+(x>>5);return x>=31?x-31:x;}
  uint64_t x=uint64_t(a)*b;
  if(p==2147483647u){x=(x&2147483647u)+(x>>31);return x>=p?x-p:x;}
  uint32_t c=uint32_t((uint64_t(1)<<31)-p);
  if(c<=1024){x=(x&2147483647u)+(x>>31)*c;x=(x&2147483647u)+(x>>31)*c;return x>=p?x-p:x;}
  return x%p;
#endif
 }
 // All supported primes are at most 2^31-1; a+b and a+p fit uint32_t.
 uint32_t add(uint32_t a,uint32_t b)const{uint32_t x=a+b;return x>=p?x-p:x;}
 uint32_t sub(uint32_t a,uint32_t b)const{return a>=b?a-b:a+p-b;}
 uint32_t inv(uint32_t a)const{
  if(!a)throw runtime_error("inverse of zero");
  uint32_t ans=1,e=p-2;while(e){if(e&1)ans=mul(ans,a);a=mul(a,a);e>>=1;}return ans;
 }
 uint32_t fromint(int64_t a)const{
  if(a==1)return 1;
  if(a==-1)return p-1;
  if(!a)return 0;
  if(a>0&&uint64_t(a)<p)return uint32_t(a);
  if(a<0&&uint64_t(-a)<p)return uint32_t(p+a);
  a%=int64_t(p);if(a<0)a+=p;return uint32_t(a);
 }
 uint32_t frombig(const cpp_int&a)const{cpp_int x=a%p;if(x<0)x+=p;return x.convert_to<uint32_t>();}
};
#ifdef HUR_PACKED31
struct Entry{uint32_t col:27,value:5;};
#else
struct Entry{uint32_t col,value;};
#endif
#include "delayed31.hpp"
inline function<void(const vector<vector<Entry>>&,const vector<uint32_t>&,uint32_t,bool,bool,const string&)>capture_elimination;
#if defined(HUR_PACKED31)
#ifdef HUR_S7_RUN
struct __attribute__((packed)) Term{uint64_t target:27,word:14,residue:5;};
static_assert(sizeof(Term)==6,"S7 term encoding");
#else
struct Term{uint64_t target:27,word:32,residue:5;};
#endif
#elif defined(HUR_FP)
struct Term{uint64_t word;uint32_t target,residue;Term(uint32_t t,uint64_t w,uint32_t v):word(w),target(t),residue(v){}Term()=default;};
#else
struct Term{uint32_t target;uint64_t word;cpp_int value;uint32_t residue=0;};
#endif
struct Gen{int p,w,s;vector<Term> d;};
inline thread_local const vector<Term>&(*boundary_provider)(const vector<Gen>&,uint32_t)=nullptr;
inline const vector<Term>&boundary_terms(const vector<Gen>&gs,uint32_t id){return boundary_provider?boundary_provider(gs,id):gs[id].d;}

// Build independent column tiles in parallel, then merge in column order.
// Each tile emits flat (row, entry) pairs; no per-tile rowcount-sized vector allocation.
template<class Generate>vector<vector<Entry>>ordered_matrix_columns(uint32_t columns,size_t rowcount,const string&phase,Field f,Generate generate){
 vector<vector<Entry>>out(rowcount);if(!columns||!rowcount)return out;
 int lanes=columns>=128?internal_workers():1;
 size_t tile=max<size_t>(32,min<size_t>(256,(size_t(columns)+lanes-1)/lanes));
 progress_phase(phase,columns);
 auto used=budget_bytes(),available=used>=memory_limit?0:memory_limit-used;
 uint64_t stamp_bytes=uint64_t(lanes)*rowcount*8;
 const bool use_stamp=rowcount<=262144&&stamp_bytes<=available/8;
 if(use_stamp)check_resources(stamp_bytes);
 if(lanes==1){
  vector<uint32_t>stamp,acc,touched;
  vector<pair<uint32_t,uint32_t>>col_buf;
  uint32_t epoch=0;
  if(use_stamp){stamp.assign(rowcount,0);acc.resize(rowcount);}
  for(size_t col=0;col<columns;col++){
   if((col&31)==0)check_resources();
   if(use_stamp){
    if(++epoch==0){fill(stamp.begin(),stamp.end(),0);epoch=1;}
    touched.clear();
    generate(uint32_t(col),[&](uint32_t row,uint32_t value){
     if(!value)return;
     if(stamp[row]!=epoch){stamp[row]=epoch;acc[row]=value;touched.push_back(row);}
     else acc[row]=f.add(acc[row],value);
    });
    for(auto row:touched)if(auto v=acc[row])out[row].push_back({uint32_t(col),v});
   }else{
    col_buf.clear();
    generate(uint32_t(col),[&](uint32_t row,uint32_t value){if(value)col_buf.push_back({row,value});});
    if(col_buf.empty())continue;
    if(col_buf.size()>1){
     sort(col_buf.begin(),col_buf.end(),[](auto a,auto b){return a.first<b.first;});
     size_t used=0;for(auto x:col_buf){if(used&&col_buf[used-1].first==x.first)col_buf[used-1].second=f.add(col_buf[used-1].second,x.second);else col_buf[used++]=x;}
     for(size_t i=0;i<used;i++)if(col_buf[i].second)out[col_buf[i].first].push_back({uint32_t(col),col_buf[i].second});
    }else{out[col_buf[0].first].push_back({uint32_t(col),col_buf[0].second});}
   }
  }
  progress_count(columns);return out;
 }
 struct TileItem{uint32_t row;Entry entry;};
 vector<vector<TileItem>>parts(lanes);
 vector<vector<uint32_t>>stamps,accs,toucheds;
 vector<uint32_t>epochs(lanes,0);
 if(use_stamp){stamps.assign(lanes,vector<uint32_t>(rowcount,0));accs.assign(lanes,vector<uint32_t>(rowcount));toucheds.resize(lanes);}
 for(size_t begin=0;begin<columns;begin+=tile*lanes){
  size_t jobs=min<size_t>(lanes,(columns-begin+tile-1)/tile);
  parallel_for(jobs,lanes,[&](size_t job){
   auto&items=parts[job];items.clear();
   auto first=begin+job*tile,last=min<size_t>(columns,first+tile);
   if(use_stamp){
    auto&stamp=stamps[job];auto&acc=accs[job];auto&touched=toucheds[job];auto&epoch=epochs[job];
    for(size_t col=first;col<last;col++){
     if((col&31)==0)check_resources();
     if(++epoch==0){fill(stamp.begin(),stamp.end(),0);epoch=1;}
     touched.clear();
     generate(uint32_t(col),[&](uint32_t row,uint32_t value){
      if(!value)return;
      if(stamp[row]!=epoch){stamp[row]=epoch;acc[row]=value;touched.push_back(row);}
      else acc[row]=f.add(acc[row],value);
     });
     for(auto row:touched)if(auto v=acc[row])items.push_back({row,{uint32_t(col),v}});
    }
   }else{
    vector<pair<uint32_t,uint32_t>>col_buf;
    for(size_t col=first;col<last;col++){
     if((col&31)==0)check_resources();
     col_buf.clear();
     generate(uint32_t(col),[&](uint32_t row,uint32_t value){if(value)col_buf.push_back({row,value});});
     if(col_buf.empty())continue;
     if(col_buf.size()>1){
      sort(col_buf.begin(),col_buf.end(),[](auto a,auto b){return a.first<b.first;});
      size_t used=0;for(auto x:col_buf){if(used&&col_buf[used-1].first==x.first)col_buf[used-1].second=f.add(col_buf[used-1].second,x.second);else col_buf[used++]=x;}
      for(size_t i=0;i<used;i++)if(col_buf[i].second)items.push_back({col_buf[i].first,{uint32_t(col),col_buf[i].second}});
     }else{items.push_back({col_buf[0].first,{uint32_t(col),col_buf[0].second}});}
    }
   }
  });
  size_t total_items=0;for(size_t job=0;job<jobs;job++)total_items+=parts[job].size();
  if(lanes>1&&total_items>=65536){
   parallel_for(lanes,lanes,[&](size_t tid){
    for(size_t job=0;job<jobs;job++){
     for(const auto&it:parts[job])if((it.row%lanes)==tid)out[it.row].push_back(it.entry);
    }
   });
  }else{
   for(size_t job=0;job<jobs;job++)for(const auto&it:parts[job])out[it.row].push_back(it.entry);
  }
  progress_count(min<size_t>(columns,begin+tile*lanes));
 }
 return out;
}

inline bool sparse_column_order=false,sparse_row_order=false;
struct Block{uint32_t offset,size,gid;int r,s;};
struct Basis {
 uint32_t size=0;vector<Block> blocks;vector<int32_t> offset;
 Basis(const vector<Gen>&gs,int p,int w,int sector):offset(gs.size(),-1){
  for(uint32_t gid=0;gid<gs.size();gid++)if(gs[gid].p==p&&gs[gid].w<w){
   int r=w-gs[gid].w,s=group_mul[sector][group_inv[gs[gid].s]];
   uint64_t count=sector_words.at(r).at(s).size();if(!count)continue;
   if(uint64_t(size)+count>INT32_MAX)throw runtime_error("matrix basis exceeds 31-bit indexing");
   offset[gid]=size;blocks.push_back({size,uint32_t(count),gid,r,s});size+=count;
  }
 }
 pair<uint32_t,uint64_t> decode(uint32_t coordinate)const{
  auto it=upper_bound(blocks.begin(),blocks.end(),coordinate,[](uint32_t j,const Block&b){return j<b.offset;});
  if(it==blocks.begin())throw runtime_error("bad basis index");--it;
  if(coordinate>=it->offset+it->size)throw runtime_error("bad basis coordinate");
  return {it->gid,sector_word(it->r,it->s,coordinate-it->offset)};
 }
};
// Coordinate functionals for the cokernel, obtained from the same elementary
// chain cancellations used by elimination. Rows contain original row indices.
struct RowQuotient {vector<uint32_t>generators;vector<vector<Entry>>functionals;};
struct Echelon {
 Field f;uint32_t ncols;vector<int32_t> pivot;
 vector<uint32_t> column_order,inverse_column_order;
 vector<vector<Entry>> rows;vector<uint32_t> independent;
 vector<vector<Entry>> lower;vector<uint32_t> lower_inverse;
 vector<vector<Entry>> small_input;
 bool capture_quotient=false;
 vector<pair<uint32_t,vector<Entry>>>dependent_rows;
 vector<uint64_t> depoffset;vector<Entry> dep;
 mutable vector<uint32_t> lift_rhs,lift_stamp,lift_heap;
 mutable uint32_t lift_epoch=0;
 uint64_t nnz=0;
 bool ordering_initialized=false,allow_reordering=true;
 Echelon(Field ff,uint32_t n,bool reorder=true):f(ff),ncols(n),pivot(n,-1),allow_reordering(reorder){
#ifdef HUR_PACKED31
 if(n>=(1u<<27))throw runtime_error("packed F31 matrix index limit; use hurwitz-fp --prime 31");
#endif
 check_resources(uint64_t(n)*12);
 // The adaptive initial boundary can have no nonzero equations. In that
 // case eliminate() is never called, but freecols()/lift() still need the
 // identity column order.
 column_order.resize(n);inverse_column_order.resize(n);
 iota(column_order.begin(),column_order.end(),0);iota(inverse_column_order.begin(),inverse_column_order.end(),0);
}
 template<class Integer>void eliminate_delayed31(const vector<vector<Entry>>&mat,const vector<uint32_t>&rowids,const string&label,bool selected_rows){
  if(capture_elimination&&rows.empty())capture_elimination(mat,rowids,ncols,selected_rows,capture_quotient,label);
  hur_profile::Scope profile(hur_profile::elimination);
  if(!ordering_initialized){
   if(allow_reordering&&(sparse_column_order||getenv("HUR_COLUMN_ORDER"))){vector<uint32_t>degree(ncols);for(auto&r:mat)for(auto x:r)degree[x.col]++;stable_sort(inverse_column_order.begin(),inverse_column_order.end(),[&](auto a,auto b){return degree[a]<degree[b];});}
   for(uint32_t j=0;j<ncols;j++)column_order[inverse_column_order[j]]=j;ordering_initialized=true;
  }
  const bool capture_lower=capture_quotient||getenv("HUR_HENSEL")!=nullptr;
  size_t count=selected_rows?rowids.size():mat.size();vector<uint32_t>roworder(count);iota(roworder.begin(),roworder.end(),0);
  auto input_row=[&](size_t ri)->const vector<Entry>&{return mat[selected_rows?rowids[ri]:ri];};
  if(sparse_row_order||getenv("HUR_REORDER"))stable_sort(roworder.begin(),roworder.end(),[&](auto a,auto b){return input_row(a).size()<input_row(b).size();});
  int lanes=ncols>=256&&count>=64?internal_workers():1;size_t panel=128;
  auto resident=budget_bytes(),available=resident>=memory_limit?0:memory_limit-resident;
  while(lanes>1&&uint64_t(ncols)*(lanes*(sizeof(Integer)+1)+panel*2*sizeof(Entry))>available/3){if(panel>16)panel/=2;else --lanes;}
  check_resources(uint64_t(ncols)*lanes*(sizeof(Integer)+1));vector<unique_ptr<Delayed31Row<Integer>>>work;for(int i=0;i<lanes;i++)work.push_back(make_unique<Delayed31Row<Integer>>(ncols));
  progress_phase("sparse delayed F31 "+label,count);uint64_t next_memory_check=nnz+(1ull<<19);
  auto reduce=[&](const vector<Entry>&input,Delayed31Row<Integer>&w,bool original,vector<Entry>&factors,bool commit,uint32_t rowid){
   for(auto x:input)w.add(original?column_order[x.col]:uint32_t(x.col),x.value);
   vector<Entry>residual;bool inserted=false;uint32_t col,value;
   while(w.next(col,value)){
    auto pi=pivot[col];if(pi<0){residual.push_back({col,value});w.drain_into(residual);
     if(commit){auto inv=f.inv(value);for(auto&x:residual)x.value=f.mul(x.value,inv);nnz+=residual.size();check_pivot_limit(nnz);if(nnz>=next_memory_check){check_resources();next_memory_check=nnz+(1ull<<19);}pivot[col]=rows.size();rows.push_back(move(residual));independent.push_back(rowid);lower.push_back(move(factors));lower_inverse.push_back(inv);inserted=true;}break;
    }
    if(capture_lower)factors.push_back({uint32_t(pi),value});w.subtract(rows[pi],value);
   }
   if(commit&&capture_quotient&&!inserted)dependent_rows.push_back({rowid,move(factors)});return residual;
  };
  if(lanes==1){progress_step("serial delayed F31 elimination");for(size_t seq=0;seq<count;seq++){if((seq&127)==0){check_resources();progress_count(seq,rows.size(),nnz);}vector<Entry>factors;auto ri=roworder[seq];reduce(input_row(ri),*work[0],true,factors,true,rowids[ri]);}return;}
  for(size_t begin=0;begin<count;begin+=panel){
   check_resources();auto length=min(panel,count-begin);vector<vector<Entry>>residual(length),factors(length);atomic<size_t>next{0};
   // Stop at the first missing pivot: the original ordered cancellation
   // factors, independent labels and continuation maps must be retained.
   progress_step("frozen delayed F31 reductions");parallel_for(lanes,lanes,[&](size_t tid){for(;;){auto j=next.fetch_add(1);if(j>=length)break;residual[j]=reduce(input_row(roworder[begin+j]),*work[tid],true,factors[j],false,0);}});
   progress_step("ordered pivot commits");for(size_t j=0;j<length;j++){auto ri=roworder[begin+j];reduce(residual[j],*work[0],false,factors[j],true,rowids[ri]);}
   progress_count(begin+length,rows.size(),nnz);
  }
 }
 void eliminate_frontier(const vector<vector<Entry>>&mat,const vector<uint32_t>&rowids,const string&label,bool selected_rows=false){
  if(f.p==31&&delayed31_enabled()){if(delayed31_fits32(ncols))eliminate_delayed31<int32_t>(mat,rowids,label,selected_rows);else eliminate_delayed31<int64_t>(mat,rowids,label,selected_rows);return;}
  if(capture_elimination&&rows.empty())capture_elimination(mat,rowids,ncols,selected_rows,capture_quotient,label);
  hur_profile::Scope profile(hur_profile::elimination);
  if(!ordering_initialized){
   if(allow_reordering&&(sparse_column_order||getenv("HUR_COLUMN_ORDER"))){vector<uint32_t>degree(ncols);for(auto&r:mat)for(auto x:r)degree[x.col]++;stable_sort(inverse_column_order.begin(),inverse_column_order.end(),[&](auto a,auto b){return degree[a]<degree[b];});}
   for(uint32_t j=0;j<ncols;j++)column_order[inverse_column_order[j]]=j;ordering_initialized=true;
  }
  const bool capture_lower=capture_quotient||getenv("HUR_HENSEL")!=nullptr;
  size_t count=selected_rows?rowids.size():mat.size();vector<uint32_t>roworder(count);iota(roworder.begin(),roworder.end(),0);
  auto input_row=[&](size_t ri)->const vector<Entry>&{return mat[selected_rows?rowids[ri]:ri];};
  if(sparse_row_order||getenv("HUR_REORDER"))stable_sort(roworder.begin(),roworder.end(),[&](auto a,auto b){return input_row(a).size()<input_row(b).size();});
  struct Workspace{vector<uint32_t>sum;SparseFrontier frontier;explicit Workspace(uint32_t n):sum(n),frontier(n){}};
  int lanes=ncols>=256&&count>=64?internal_workers():1;size_t panel=128;
  auto available=memory_limit>budget_bytes()?memory_limit-budget_bytes():0;
  // Reserve conservative space for scratch, residuals and captured factors.
  while(lanes>1&&uint64_t(ncols)*(lanes*5+panel*2*sizeof(Entry))>available/3){if(panel>16)panel/=2;else --lanes;}
  vector<unique_ptr<Workspace>>work;for(int i=0;i<lanes;i++)work.push_back(make_unique<Workspace>(ncols));
  progress_phase("sparse bitmap "+label,count);uint64_t next_memory_check=nnz+(1ull<<19);
  auto reduce=[&](const vector<Entry>&input,Workspace&w,bool original,vector<Entry>&factors,bool commit,uint32_t rowid){
   for(auto x:input){auto j=original?column_order[x.col]:uint32_t(x.col);w.sum[j]=x.value;w.frontier.insert(j);}
   vector<Entry>residual;bool inserted=false;uint64_t operations=0;
   while(!w.frontier.empty()){
    auto j=w.frontier.pop_first();auto value=w.sum[j];w.sum[j]=0;auto pi=pivot[j];
    if(pi<0){residual.push_back({j,value});while(!w.frontier.empty()){auto k=w.frontier.pop_first();residual.push_back({k,w.sum[k]});w.sum[k]=0;}
     if(commit){auto inv=f.inv(value);for(auto&x:residual)x.value=f.mul(x.value,inv);nnz+=residual.size();if(nnz>=next_memory_check){check_resources();next_memory_check=nnz+(1ull<<19);}check_pivot_limit(nnz);pivot[j]=rows.size();rows.push_back(move(residual));independent.push_back(rowid);lower.push_back(move(factors));lower_inverse.push_back(inv);inserted=true;}break;
    }
    if(capture_lower)factors.push_back({uint32_t(pi),value});auto&r=rows[pi];for(size_t k=1;k<r.size();k++){auto x=r[k];auto v=f.sub(w.sum[x.col],f.mul(value,x.value));w.sum[x.col]=v;if(v)w.frontier.insert(x.col);else w.frontier.erase(x.col);}
    if((operations+=r.size())>1048576){check_resources();operations=0;}
   }
   if(commit&&capture_quotient&&!inserted)dependent_rows.push_back({rowid,move(factors)});return residual;
  };
  if(lanes==1){progress_step("serial sparse elimination");for(size_t seq=0;seq<count;seq++){if((seq&127)==0){check_resources();progress_count(seq,rows.size(),nnz);}vector<Entry>factors;auto ri=roworder[seq];reduce(input_row(ri),*work[0],true,factors,true,rowids[ri]);}return;}
  for(size_t begin=0;begin<count;begin+=panel){
   check_resources();auto length=min(panel,count-begin);vector<vector<Entry>>residual(length),factors(length);atomic<size_t>next{0};
   // Stop at the FIRST missing pivot. Reducing past it would change the
   // serial cancellation factors and therefore the continuation maps.
   progress_step("frozen reductions");parallel_for(lanes,lanes,[&](size_t tid){for(;;){auto j=next.fetch_add(1);if(j>=length)break;residual[j]=reduce(input_row(roworder[begin+j]),*work[tid],true,factors[j],false,0);}});
   progress_step("ordered pivot commits");for(size_t j=0;j<length;j++){auto ri=roworder[begin+j];reduce(residual[j],*work[0],false,factors[j],true,rowids[ri]);}
   progress_count(begin+length,rows.size(),nnz);
  }
 }
 void eliminate(const vector<vector<Entry>>&mat,const vector<uint32_t>&rowids,const string&label,bool selected_rows=false){
  if(getenv("HUR_SPARSE_BITMAP")){eliminate_frontier(mat,rowids,label,selected_rows);return;}
  if(!ordering_initialized){
  column_order.resize(ncols);inverse_column_order.resize(ncols);iota(inverse_column_order.begin(),inverse_column_order.end(),0);
  if(allow_reordering&&(sparse_column_order||getenv("HUR_COLUMN_ORDER"))){
   vector<uint32_t>degree(ncols);for(auto&r:mat)for(auto e:r)degree[e.col]++;
   stable_sort(inverse_column_order.begin(),inverse_column_order.end(),[&](auto a,auto b){return degree[a]<degree[b];});
  }
  for(uint32_t i=0;i<ncols;i++)column_order[inverse_column_order[i]]=i;
  ordering_initialized=true;
  }
  vector<uint32_t> spa(ncols);vector<uint64_t> bits((ncols+63)/64);
  const bool capture_lower=capture_quotient||getenv("HUR_HENSEL")!=nullptr;
  auto nextbit=[&](uint32_t start){
   uint32_t wi=start/64;if(wi>=bits.size())return ncols;
   uint64_t v=bits[wi]&(~uint64_t(0)<<(start%64));
   while(!v){if(++wi>=bits.size())return ncols;v=bits[wi];}
   return min(ncols,wi*64+uint32_t(__builtin_ctzll(v)));
  };
  auto progress=Clock::now();uint64_t next_memory_check=nnz+(1ull<<19);
  size_t count=selected_rows?rowids.size():mat.size();
  progress_phase("elimination "+label+" rows",count);
  auto input_row=[&](size_t ri)->const vector<Entry>&{return mat[selected_rows?rowids[ri]:ri];};
  vector<uint32_t> roworder(count);iota(roworder.begin(),roworder.end(),0);
  if(sparse_row_order||getenv("HUR_REORDER"))stable_sort(roworder.begin(),roworder.end(),[&](auto a,auto b){return input_row(a).size()<input_row(b).size();});
  for(size_t seq=0;seq<count;seq++){
   if((seq&127)==0){check_resources();progress_count(seq,rows.size(),nnz);}size_t ri=roworder[seq];
   vector<Entry> lowerrow;bool inserted=false;
   for(auto x:input_row(ri)){assert(x.value);uint32_t j=column_order[x.col];spa[j]=x.value;bits[j/64]|=uint64_t(1)<<(j%64);}
   uint32_t j=nextbit(0);
   while(j<ncols){
    int32_t pi=pivot[j];
    if(pi<0){
     uint32_t iv=f.inv(spa[j]);vector<Entry> row;
     for(uint32_t wi=j/64;wi<bits.size();wi++){
      uint64_t v=bits[wi];
      while(v){uint32_t k=wi*64+__builtin_ctzll(v);row.push_back({k,f.mul(spa[k],iv)});spa[k]=0;v&=v-1;}
      bits[wi]=0;
     }
     nnz+=row.size();if(nnz>=next_memory_check){check_resources();next_memory_check=nnz+(1ull<<19);}check_pivot_limit(nnz);
     pivot[j]=rows.size();rows.push_back(move(row));independent.push_back(rowids[ri]);lower.push_back(move(lowerrow));lower_inverse.push_back(iv);inserted=true;break;
    }
    uint32_t factor=spa[j];
    if(capture_lower)lowerrow.push_back({uint32_t(pi),factor});
    for(auto x:rows[pi]){
     uint32_t v=f.sub(spa[x.col],f.mul(factor,x.value));spa[x.col]=v;
     if(v)bits[x.col/64]|=uint64_t(1)<<(x.col%64);
     else bits[x.col/64]&=~(uint64_t(1)<<(x.col%64));
    }
    j=nextbit(j);
   }
   if(capture_quotient&&!inserted)dependent_rows.push_back({rowids[ri],move(lowerrow)});
   if(elapsed(progress)>progress_interval){
    ostringstream ss;ss<<"progress "<<label<<" rows="<<seq+1<<"/"<<count<<" rank="<<rows.size()<<" pivot_entries="<<nnz<<" peak_MiB="<<rss_kib()/1024.;logline(ss.str());progress=Clock::now();
   }
  }
 }
 shared_ptr<RowQuotient>row_quotient()const{
  hur_profile::Scope profile(hur_profile::quotient);
  if(!capture_quotient)throw runtime_error("chain cancellation data was not retained");
  auto out=make_shared<RowQuotient>();out->generators.resize(dependent_rows.size());out->functionals.resize(dependent_rows.size());progress_phase("homology maps from chain cancellations",dependent_rows.size());
  struct Workspace{vector<uint32_t>sum;SparseFrontier frontier;explicit Workspace(size_t n):sum(n),frontier(n){}};
  int lanes=dependent_rows.size()>8?internal_workers():1;check_resources(uint64_t(lanes)*rows.size()*5);vector<unique_ptr<Workspace>>work;for(int i=0;i<lanes;i++)work.push_back(make_unique<Workspace>(rows.size()));atomic<size_t>next{0};
  parallel_for(lanes,lanes,[&](size_t tid){auto&sum=work[tid]->sum;auto&frontier=work[tid]->frontier;for(;;){auto r=next.fetch_add(1);if(r>=dependent_rows.size())break;check_resources();auto&dependent=dependent_rows[r];
   for(auto x:dependent.second){auto v=f.add(sum[x.col],x.value);sum[x.col]=v;if(v)frontier.insert(x.col);else frontier.erase(x.col);}
   vector<Entry>functional{{dependent.first,1}};
   while(!frontier.empty()){
    auto i=frontier.pop_last();auto value=f.mul(sum[i],lower_inverse[i]);sum[i]=0;if(!value)continue;
    functional.push_back({independent[i],f.sub(0,value)});
    for(auto x:lower[i]){auto v=f.sub(sum[x.col],f.mul(value,x.value));sum[x.col]=v;if(v)frontier.insert(x.col);else frontier.erase(x.col);}
   }
   sort(functional.begin(),functional.end(),[](auto a,auto b){return a.col<b.col;});out->generators[r]=dependent.first;out->functionals[r]=move(functional);
  }});
  progress_count(dependent_rows.size());return out;
 }
 vector<uint32_t> freecols()const{vector<uint32_t> v;for(uint32_t j=0;j<ncols;j++)if(pivot[j]<0)v.push_back(inverse_column_order[j]);sort(v.begin(),v.end());return v;}
 void dependencies(bool keep_elimination=true){
  hur_profile::Scope profile(hur_profile::dependencies);
  progress_phase("kernel dependency rows",rows.size());progress_step("serial dependency index");
  if(!keep_elimination){
   vector<vector<Entry>>().swap(lower);vector<uint32_t>().swap(lower_inverse);
   vector<pair<uint32_t,vector<Entry>>>().swap(dependent_rows);
  }
  depoffset.assign(ncols+1,0);
  for(auto &r:rows)for(size_t i=1;i<r.size();i++)depoffset[r[i].col+1]++;
  for(size_t i=1;i<depoffset.size();i++)depoffset[i]+=depoffset[i-1];
  {lock_guard<mutex>lock(allocation_mutex);check_resources(uint64_t(depoffset.back())*sizeof(Entry));dep.resize(depoffset.back());}auto at=depoffset;
  for(auto&r:rows){
   for(size_t i=1;i<r.size();i++)dep[at[r[i].col]++]={r[0].col,r[i].value};
   if(!keep_elimination)vector<Entry>().swap(r);
  }
  progress_count(rows.size());
  if(!keep_elimination)vector<vector<Entry>>().swap(rows);
 }
 void prepare_kernel_lifts(){dependencies(false);}
 template<class Integer>vector<Entry>lift_delayed31(uint32_t j)const{
  static thread_local unique_ptr<Delayed31Row<Integer>>work;if(!work||work->size()!=ncols){check_resources(uint64_t(ncols)*(sizeof(Integer)+1));work=make_unique<Delayed31Row<Integer>>(ncols);}auto&w=*work;j=column_order[j];
  vector<Entry>out{{j,1}};w.subtract_entries(dep,depoffset[j],depoffset[j+1],1);uint32_t col,value;
  while(w.next_last(col,value)){out.push_back({col,value});w.subtract_entries(dep,depoffset[col],depoffset[col+1],value);}
  for(auto&x:out)x.col=inverse_column_order[x.col];sort(out.begin(),out.end(),[](auto a,auto b){return a.col<b.col;});return out;
 }
 vector<Entry> lift(uint32_t j)const{
  hur_profile::Scope profile(hur_profile::lift);
  if(getenv("HUR_SPARSE_BITMAP")&&f.p==31&&delayed31_enabled()){if(delayed31_fits32(ncols))return lift_delayed31<int32_t>(j);return lift_delayed31<int64_t>(j);}
  if(getenv("HUR_SPARSE_BITMAP")){
   struct Workspace{vector<uint32_t>sum;SparseFrontier frontier;Workspace(uint32_t n):sum(n),frontier(n){}};static thread_local unique_ptr<Workspace>work;
   if(!work||work->sum.size()!=ncols){check_resources(uint64_t(ncols)*5);work=make_unique<Workspace>(ncols);}auto&w=*work;j=column_order[j];
   auto propagate=[&](uint32_t k,uint32_t value){for(uint64_t i=depoffset[k];i<depoffset[k+1];i++){auto x=dep[i];auto v=f.sub(w.sum[x.col],f.mul(x.value,value));w.sum[x.col]=v;if(v)w.frontier.insert(x.col);else w.frontier.erase(x.col);}};
   vector<Entry>out{{j,1}};propagate(j,1);while(!w.frontier.empty()){auto k=w.frontier.pop_last();auto value=w.sum[k];w.sum[k]=0;out.push_back({k,value});propagate(k,value);}
   for(auto&x:out)x.col=inverse_column_order[x.col];sort(out.begin(),out.end(),[](auto a,auto b){return a.col<b.col;});return out;
  }
  j=column_order[j];
  if(lift_rhs.size()!=ncols){lift_rhs.resize(ncols);lift_stamp.assign(ncols,0);}
  if(++lift_epoch==0){fill(lift_stamp.begin(),lift_stamp.end(),0);lift_epoch=1;}
  lift_heap.clear();
  auto propagate=[&](uint32_t k,uint32_t val){
   for(uint64_t i=depoffset[k];i<depoffset[k+1];i++){
    auto x=dep[i];
    if(lift_stamp[x.col]!=lift_epoch){lift_stamp[x.col]=lift_epoch;lift_rhs[x.col]=0;lift_heap.push_back(x.col);push_heap(lift_heap.begin(),lift_heap.end());}
    lift_rhs[x.col]=f.sub(lift_rhs[x.col],f.mul(x.value,val));
   }
  };
  vector<Entry> out{{j,1}};propagate(j,1);
  while(!lift_heap.empty()){
   pop_heap(lift_heap.begin(),lift_heap.end());uint32_t k=lift_heap.back();lift_heap.pop_back();uint32_t val=lift_rhs[k];
   if(val){out.push_back({k,val});propagate(k,val);}
  }
  for(auto&e:out)e.col=inverse_column_order[e.col];sort(out.begin(),out.end(),[](auto a,auto b){return a.col<b.col;});return out;
 }
 vector<Entry> solve_independent(const vector<uint32_t>&rhs)const{
  vector<uint32_t>y(rows.size());
  for(uint32_t i=0;i<rows.size();i++){uint32_t z=rhs[i];for(auto e:lower[i])z=f.sub(z,f.mul(e.value,y[e.col]));y[i]=f.mul(z,lower_inverse[i]);}
  vector<uint32_t>v(ncols);vector<uint8_t>seen(ncols);priority_queue<uint32_t>heap;
  for(uint32_t i=0;i<rows.size();i++)if(y[i]){uint32_t k=rows[i][0].col;v[k]=y[i];seen[k]=1;heap.push(k);}
  vector<Entry>out;
  while(!heap.empty()){
   uint32_t k=heap.top();heap.pop();uint32_t z=v[k];if(!z)continue;out.push_back({k,z});
   for(uint64_t i=depoffset[k];i<depoffset[k+1];i++){auto e=dep[i];v[e.col]=f.sub(v[e.col],f.mul(e.value,z));if(!seen[e.col]){seen[e.col]=1;heap.push(e.col);}}
  }
  for(auto&e:out)e.col=inverse_column_order[e.col];sort(out.begin(),out.end(),[](auto a,auto b){return a.col<b.col;});return out;
 }
};
#include "partial_initial.hpp"
template<class Integer>inline void certify_initial_delayed31(Echelon&e,vector<vector<Entry>>&matrix,const vector<uint32_t>&order,const vector<uint8_t>&selected,vector<unique_ptr<Delayed31Row<Integer>>>*reused_work=nullptr){
 int lanes=internal_workers();auto resident=budget_bytes(),available=resident>=memory_limit?0:memory_limit-resident;
 while(lanes>1&&uint64_t(lanes)*e.ncols*(sizeof(Integer)+1)>available/8)--lanes;
 vector<unique_ptr<Delayed31Row<Integer>>>local_work;
 auto&work=reused_work?*reused_work:local_work;
 if(work.size()<size_t(lanes)){
  check_resources(uint64_t(size_t(lanes)-work.size())*e.ncols*(sizeof(Integer)+1));
  while(work.size()<size_t(lanes))work.push_back(make_unique<Delayed31Row<Integer>>(e.ncols));
 }
 const bool triangular=getenv("HUR_STREAM_TRIANGULAR")!=nullptr;uint64_t next_memory_check=e.nnz+(1ull<<19);
 auto reduce=[&](vector<Entry>input,Delayed31Row<Integer>&w,bool original){
  if(!original){
   bool hit=false;for(auto x:input)if(e.pivot[x.col]>=0){hit=true;break;}
   if(!hit)return input;
  }
  w.load(input,original,e.column_order);vector<Entry>().swap(input);
  vector<Entry>out;uint32_t col,value;while(w.next(col,value)){
   auto pi=e.pivot[col];if(pi<0){out.push_back({col,value});if(triangular){w.drain_into(out);break;}}else if(e.rows[pi].size()>1)w.subtract(e.rows[pi],value);
  }return out;
 };
 auto commit=[&](vector<Entry>&input,uint32_t id){
  bool hit=false;for(auto x:input)if(e.pivot[x.col]>=0){hit=true;break;}
  vector<Entry>row=hit?reduce(move(input),*work[0],false):move(input);
  if(row.empty())return;auto inv=e.f.inv(row[0].value);if(inv!=1)for(auto&x:row)x.value=e.f.mul(x.value,inv);
  e.nnz+=row.size();check_pivot_limit(e.nnz);if(e.nnz>=next_memory_check){check_resources();next_memory_check=e.nnz+(1ull<<19);}e.pivot[row[0].col]=e.rows.size();e.rows.push_back(move(row));e.independent.push_back(id);e.lower.emplace_back();e.lower_inverse.push_back(inv);
 };
 size_t resume=initial_panel_hooks?initial_panel_hooks->resume:0;if(resume>order.size())throw runtime_error("partial initial row cursor exceeds regenerated matrix");
 progress_phase("exact delayed F31 sparse certificate",order.size());
 if(lanes==1){progress_step("serial delayed F31 elimination");for(size_t j=resume;j<order.size()&&e.rows.size()<e.ncols;j++){
   if((j&127)==0){check_resources();progress_count(j,e.rows.size(),e.nnz);}auto id=order[j];if(!selected[id]){auto row=reduce(move(matrix[id]),*work[0],true);if(!row.empty())commit(row,id);}if(initial_panel_hooks)initial_panel_hooks->committed=j+1;if((j&127)==127)initial_panel_progress(e,j+1);
  }return;
 }
 size_t batch=32768;if(auto v=getenv("HUR_CERT_BATCH"))batch=max<size_t>(256,strtoull(v,nullptr,10));
 for(size_t begin=resume;begin<order.size()&&e.rows.size()<e.ncols;begin+=batch){
  auto count=min(batch,order.size()-begin);vector<vector<Entry>>residuals(count);check_resources();progress_count(begin,e.rows.size(),e.nnz);
  size_t snapshot_rank=e.rows.size();
  progress_step("frozen delayed F31 reductions");{hur_profile::Scope timing(hur_profile::initial_snapshot);atomic<size_t>snap_next{0};parallel_for(lanes,lanes,[&](size_t tid){for(;;){auto j0=snap_next.fetch_add(16,memory_order_relaxed);if(j0>=count)break;auto j1=min(count,j0+16);check_resources();for(size_t j=j0;j<j1;j++){auto id=order[begin+j];if(!selected[id])residuals[j]=reduce(move(matrix[id]),*work[tid],true);}}});}
  size_t panel=256;if(auto v=getenv("HUR_INITIAL_PANEL"))panel=max<size_t>(8,min<size_t>(4096,strtoull(v,nullptr,10)));auto used=budget_bytes(),room=used>=memory_limit?0:memory_limit-used;while(panel>8&&uint64_t(panel)*e.ncols*sizeof(Entry)>room/4)panel/=2;
  for(size_t base=0;base<count&&e.rows.size()<e.ncols;base+=panel){
   auto length=min(panel,count-base);
   bool any_nonempty=false;for(size_t j=0;j<length;j++)if(!residuals[base+j].empty()){any_nonempty=true;break;}
   if(!any_nonempty){if(initial_panel_hooks)initial_panel_hooks->committed=begin+base+length;initial_panel_progress(e,begin+base+length);continue;}
   if(e.rows.size()==snapshot_rank){
    progress_step("ordered pivot commits");{hur_profile::Scope timing(hur_profile::initial_commit);for(size_t j=0;j<length&&e.rows.size()<e.ncols;j++){if(!residuals[base+j].empty())commit(residuals[base+j],order[begin+base+j]);if(initial_panel_hooks)initial_panel_hooks->committed=begin+base+j+1;}}
   }else{
    vector<vector<Entry>>prefix(length);atomic<size_t>next{0};
    progress_step("frozen delayed F31 reductions");{hur_profile::Scope timing(hur_profile::initial_panel);parallel_for(lanes,lanes,[&](size_t tid){for(;;){auto j=next.fetch_add(1,memory_order_relaxed);if(j>=length)break;if(!residuals[base+j].empty())prefix[j]=reduce(move(residuals[base+j]),*work[tid],false);}});}
    progress_step("ordered pivot commits");{hur_profile::Scope timing(hur_profile::initial_commit);for(size_t j=0;j<length&&e.rows.size()<e.ncols;j++){if(!prefix[j].empty())commit(prefix[j],order[begin+base+j]);if(initial_panel_hooks)initial_panel_hooks->committed=begin+base+j+1;}}
   }
   initial_panel_progress(e,begin+base+length);
   check_resources();progress_count(begin+base+length,e.rows.size(),e.nnz);
  }
 }
}
inline void certify_initial_space(Echelon&e,vector<vector<Entry>>&matrix,const vector<uint32_t>&order,const vector<uint8_t>&selected){
 if(getenv("HUR_SPARSE_BITMAP")&&e.f.p==31&&(delayed31_enabled()||(initial_panel_hooks&&initial_panel_hooks->resume))){
  try{if(delayed31_fits32(e.ncols))certify_initial_delayed31<int32_t>(e,matrix,order,selected);else certify_initial_delayed31<int64_t>(e,matrix,order,selected);}
  catch(...){auto failure=current_exception();if(initial_panel_hooks)try{initial_panel_progress(e,initial_panel_hooks->committed,true);}catch(const exception&error){logline("PARTIAL_SAVE_FAILED "+string(error.what())+"; previous atomic snapshot retained",true);}rethrow_exception(failure);}return;
 }
 if(getenv("HUR_SPARSE_BITMAP")){
  int certificate_workers=internal_workers();
  if(certificate_workers>1){
   struct Workspace{vector<uint32_t>sum;SparseFrontier frontier;Workspace(uint32_t n):sum(n),frontier(n){}};
   vector<unique_ptr<Workspace>>workspaces;check_resources(uint64_t(certificate_workers)*e.ncols*5);for(int i=0;i<certificate_workers;i++)workspaces.push_back(make_unique<Workspace>(e.ncols));
   auto reduce=[&](vector<Entry>input,Workspace&w,bool original){
    auto add=[&](uint32_t j,uint32_t value){auto v=e.f.add(w.sum[j],value);w.sum[j]=v;if(v)w.frontier.insert(j);else w.frontier.erase(j);};
    for(auto x:input)add(original?e.column_order[x.col]:x.col,x.value);vector<Entry>().swap(input);vector<Entry>row;
    while(!w.frontier.empty()){auto j=w.frontier.pop_first();auto value=w.sum[j];w.sum[j]=0;auto pi=e.pivot[j];if(pi<0){row.push_back({j,value});if(getenv("HUR_STREAM_TRIANGULAR")){while(!w.frontier.empty()){auto k=w.frontier.pop_first();row.push_back({k,w.sum[k]});w.sum[k]=0;}break;}continue;}auto&r=e.rows[pi];for(size_t k=1;k<r.size();k++)add(r[k].col,e.f.sub(0,e.f.mul(value,r[k].value)));}return row;
   };
   size_t batch=32768;if(auto setting=getenv("HUR_CERT_BATCH"))batch=max<size_t>(256,strtoull(setting,nullptr,10));progress_phase("exact parallel sparse bitmap certificate",order.size());
   for(size_t begin=0;begin<order.size()&&e.rows.size()<e.ncols;begin+=batch){
    auto count=min(batch,order.size()-begin);vector<vector<Entry>>residuals(count);check_resources();progress_count(begin,e.rows.size(),e.nnz);
    progress_step("frozen reductions");{hur_profile::Scope timing(hur_profile::initial_snapshot);parallel_for(certificate_workers,certificate_workers,[&](size_t tid){auto&w=*workspaces[tid];for(size_t j=tid;j<count;j+=certificate_workers){if((j&1023)==tid)check_resources();auto id=order[begin+j];if(!selected[id])residuals[j]=reduce(move(matrix[id]),w,true);}});}
    // Initial rows are FULL normal forms (no cancellation factors). New
    // pivots have zero coordinates in every frozen pivot column, so full
    // frozen reductions commute with subsequent ordered pivot commits.
    // The triangular opt-in still stops at its first missing pivot.
    size_t panel=128;if(auto v=getenv("HUR_INITIAL_PANEL"))panel=max<size_t>(8,min<size_t>(4096,strtoull(v,nullptr,10)));auto room=memory_limit>budget_bytes()?memory_limit-budget_bytes():0;while(panel>8&&uint64_t(panel)*e.ncols*sizeof(Entry)>room/4)panel/=2;
    for(size_t base=0;base<count;base+=panel){auto length=min(panel,count-base);vector<vector<Entry>>prefix(length);atomic<size_t>next{0};
     progress_step("frozen reductions");{hur_profile::Scope timing(hur_profile::initial_panel);parallel_for(certificate_workers,certificate_workers,[&](size_t tid){auto&w=*workspaces[tid];for(;;){auto j=next.fetch_add(1);if(j>=length)break;{auto row=move(residuals[base+j]);for(auto x:row){w.sum[x.col]=x.value;w.frontier.insert(x.col);}}auto&out=prefix[j];uint64_t ops=0;
      while(!w.frontier.empty()){auto col=w.frontier.pop_first();auto value=w.sum[col];w.sum[col]=0;auto pi=e.pivot[col];if(pi<0){out.push_back({col,value});if(getenv("HUR_STREAM_TRIANGULAR")){while(!w.frontier.empty()){auto k=w.frontier.pop_first();out.push_back({k,w.sum[k]});w.sum[k]=0;}break;}continue;}auto&r=e.rows[pi];for(size_t k=1;k<r.size();k++){auto x=r[k];auto v=e.f.sub(w.sum[x.col],e.f.mul(value,x.value));w.sum[x.col]=v;if(v)w.frontier.insert(x.col);else w.frontier.erase(x.col);}if((ops+=r.size())>1048576){check_resources();ops=0;}}
     }});}
     progress_step("ordered pivot commits");{hur_profile::Scope timing(hur_profile::initial_commit);for(size_t j=0;j<length;j++)if(!prefix[j].empty()){
      auto row=reduce(move(prefix[j]),*workspaces[0],false);if(row.empty())continue;auto inv=e.f.inv(row[0].value);for(auto&x:row)x.value=e.f.mul(x.value,inv);e.pivot[row[0].col]=e.rows.size();e.nnz+=row.size();e.rows.push_back(move(row));e.independent.push_back(order[begin+base+j]);e.lower.emplace_back();e.lower_inverse.push_back(inv);check_pivot_limit(e.nnz);
     }}
     check_resources();progress_count(begin+base+length,e.rows.size(),e.nnz);
    }
   }return;
  }
  vector<uint32_t>sum(e.ncols);SparseFrontier frontier(e.ncols);size_t visited=0;progress_phase("exact initial sparse bitmap certificate",order.size());
  auto add=[&](uint32_t j,uint32_t value){auto v=e.f.add(sum[j],value);sum[j]=v;if(v)frontier.insert(j);else frontier.erase(j);};
  for(auto id:order){
   if((visited++&1023)==0){check_resources();progress_count(visited,e.rows.size(),e.nnz);}if(selected[id])continue;if(e.rows.size()==e.ncols)break;
   for(auto x:matrix[id])add(e.column_order[x.col],x.value);vector<Entry>().swap(matrix[id]);vector<Entry>row;
   while(!frontier.empty()){auto j=frontier.pop_first();auto value=sum[j];sum[j]=0;auto pi=e.pivot[j];if(pi<0){row.push_back({j,value});if(getenv("HUR_STREAM_TRIANGULAR")){while(!frontier.empty()){auto k=frontier.pop_first();row.push_back({k,sum[k]});sum[k]=0;}break;}continue;}auto&r=e.rows[pi];for(size_t k=1;k<r.size();k++)add(r[k].col,e.f.sub(0,e.f.mul(value,r[k].value)));}
   if(row.empty())continue;auto inv=e.f.inv(row[0].value);for(auto&x:row)x.value=e.f.mul(x.value,inv);e.pivot[row[0].col]=e.rows.size();e.nnz+=row.size();e.rows.push_back(move(row));e.independent.push_back(id);e.lower.emplace_back();e.lower_inverse.push_back(inv);check_pivot_limit(e.nnz);
  }return;
 }
 const char*setting=getenv("S7_PROOF");bool dense=e.ncols<=262144;if(setting&&string(setting)=="heap")dense=false;if(setting&&string(setting)=="bitset")dense=true;
 if(dense){vector<uint32_t>ids;for(auto j:order)if(!selected[j])ids.push_back(j);e.eliminate(matrix,ids,"exact initial row-space certificate",true);return;}
 vector<uint32_t>sum(e.ncols),stamp(e.ncols),heap;uint32_t epoch=0;size_t visited=0;progress_phase("exact initial sparse row-space certificate",order.size());
 for(auto id:order){if((visited++&1023)==0){check_resources();progress_count(visited,e.rows.size(),e.nnz);}if(selected[id])continue;if(e.rows.size()==e.ncols)break;if(++epoch==0){fill(stamp.begin(),stamp.end(),0);epoch=1;}heap.clear();
  auto add=[&](uint32_t j,uint32_t v){if(!v)return;if(stamp[j]!=epoch){stamp[j]=epoch;sum[j]=0;heap.push_back(j);push_heap(heap.begin(),heap.end(),greater<uint32_t>());}sum[j]=e.f.add(sum[j],v);};
  for(auto x:matrix[id])add(e.column_order[x.col],x.value);vector<Entry>().swap(matrix[id]);vector<Entry>row;
  while(!heap.empty()){pop_heap(heap.begin(),heap.end(),greater<uint32_t>());auto j=heap.back();heap.pop_back();auto v=sum[j];if(!v)continue;auto pivot=e.pivot[j];if(pivot<0){row.push_back({j,v});continue;}auto&r=e.rows[pivot];for(size_t k=1;k<r.size();k++)add(r[k].col,e.f.sub(0,e.f.mul(v,r[k].value)));}
  if(row.empty())continue;auto inv=e.f.inv(row[0].value);for(auto&x:row)x.value=e.f.mul(x.value,inv);e.pivot[row[0].col]=e.rows.size();e.nnz+=row.size();e.rows.push_back(move(row));e.independent.push_back(id);e.lower.emplace_back();e.lower_inverse.push_back(inv);check_pivot_limit(e.nnz);
 }
}
struct Candidate{int p,w,s;uint32_t free;vector<Entry> v;};
struct SectorResult{vector<uint32_t> beta;vector<Candidate> cycles;vector<Gen>qgens;};

#ifndef HUR_FP
cpp_int abig(cpp_int a){return a<0?-a:a;}
cpp_int gcd_big(cpp_int a,cpp_int b){a=abig(a);b=abig(b);while(b!=0){cpp_int r=a%b;a=b;b=r;}return a;}
cpp_int isqrt_big(const cpp_int&a){if(!a)return 0;cpp_int x=cpp_int(1)<<((a.bit_index()+2)/2);while(true){cpp_int y=(x+a/x)/2;if(y>=x)return x;x=y;}}
bool rational_reconstruct(const cpp_int&r,const cpp_int&m,const cpp_int&B,cpp_int&num,cpp_int&den){
 if(r<=B){num=r;den=1;return true;}if(m-r<=B){num=r-m;den=1;return true;}
 cpp_int a=m,b=r,u=0,v=1;
 while(abig(b)>B){cpp_int q=a/b,rr=a-q*b,tt=u-q*v;a=b;b=rr;u=v;v=tt;}
 if(!v||abig(v)>B||gcd_big(b,v)!=1)return false;
 if(v<0){b=-b;v=-v;}if((b-r*v)%m!=0)return false;num=b;den=v;return true;
}
struct CrtCycle{int p,w,s;uint32_t free;vector<pair<uint32_t,cpp_int>> v;};
vector<CrtCycle> initial_crt(const vector<SectorResult>&rr){
 vector<CrtCycle> out;for(auto&s:rr)for(auto&c:s.cycles){CrtCycle q{c.p,c.w,c.s,c.free,{}};q.v.reserve(c.v.size());for(auto x:c.v)q.v.push_back({x.col,cpp_int(x.value)});out.push_back(move(q));}return out;
}
bool merge_crt(vector<CrtCycle>&old,const cpp_int&M,const vector<SectorResult>&rr,Field f,const vector<uint8_t>*done=nullptr){
 vector<const Candidate*> newer;for(auto&s:rr)for(auto&c:s.cycles)newer.push_back(&c);
 if(old.size()!=newer.size())return false;
 // Validate the entire profile before modifying any CRT coefficient. A bad
 // prime must leave the saved reconstruction completely unchanged.
 for(size_t i=0;i<old.size();i++){auto&a=old[i];auto&b=*newer[i];if(a.p!=b.p||a.w!=b.w||a.s!=b.s||a.free!=b.free)return false;}
 uint32_t inv=f.inv(f.frombig(M));
 for(size_t i=0;i<old.size();i++){
  auto&a=old[i];auto&b=*newer[i];
  if(done&&(*done)[i])continue;
  vector<pair<uint32_t,cpp_int>> merged;merged.reserve(max(a.v.size(),b.v.size()));size_t x=0,y=0;
  while(x<a.v.size()||y<b.v.size()){
   uint32_t j=min(x<a.v.size()?a.v[x].first:UINT32_MAX,y<b.v.size()?b.v[y].col:UINT32_MAX);
   cpp_int val=0;uint32_t nv=0;if(x<a.v.size()&&a.v[x].first==j)val=move(a.v[x++].second);
   if(y<b.v.size()&&b.v[y].col==j)nv=b.v[y++].value;
   uint32_t t=f.mul(f.sub(nv,f.frombig(val)),inv);val+=M*t;if(val!=0)merged.push_back({j,move(val)});
  }
  a.v=move(merged);
 }
 return true;
}
bool rational_reconstruct_asymmetric(const cpp_int&r,const cpp_int&m,const cpp_int&N,const cpp_int&D,cpp_int&num,cpp_int&den){
 if(r<=N){num=r;den=1;return true;}if(m-r<=N){num=r-m;den=1;return true;}
 cpp_int a=m,b=r,u=0,v=1;
 while(abig(b)>N){cpp_int q=a/b,rr=a-q*b,tt=u-q*v;a=b;b=rr;u=v;v=tt;}
 if(!v||abig(v)>D||gcd_big(b,v)!=1)return false;
 if(v<0){b=-b;v=-v;}if((b-r*v)%m!=0)return false;num=b;den=v;return true;
}
bool reconstruct_one(const vector<Gen>&gs,const CrtCycle&c,const cpp_int&M,int dbits,Gen&g){
 cpp_int D=cpp_int(1)<<dbits,N=(M-1)/(2*D);Basis basis(gs,c.p-1,c.w,c.s);
 vector<pair<cpp_int,cpp_int>>rat;rat.reserve(c.v.size());cpp_int common=1;
 for(auto&v:c.v){cpp_int a,b;if(!rational_reconstruct_asymmetric(v.second,M,N,D,a,b))return false;
  rat.push_back({a,b});if(b!=1)common=common/gcd_big(common,b)*b;if(common.bit_index()>4096)return false;
 }
 g={c.p,c.w,c.s,{}};g.d.reserve(c.v.size());cpp_int content=0;
 for(size_t i=0;i<c.v.size();i++){
  cpp_int z=rat[i].first*(common/rat[i].second);if(!z)continue;
  auto [gid,word]=basis.decode(c.v[i].first);if(content!=1)content=gcd_big(content,z);g.d.push_back({gid,word,move(z),0});
 }
 if(!content)return false;if(content!=1)for(auto&t:g.d)t.value/=content;return true;
}
bool verify_one(const vector<Gen>&gs,const Gen&g,Shuffle&sh,bool exact){
 if(g.p==1)return true;
 auto progress=Clock::now();uint64_t visited=0;auto pulse=[&](){if((++visited&8191)==0){check_resources();if(elapsed(progress)>progress_interval){logline("EXACT RESIDUAL w="+to_string(g.w)+" s="+to_string(g.s)+" p="+to_string(g.p)+" terms="+to_string(visited));progress=Clock::now();}}};
 if(exact){
  unordered_map<WideKey,cpp_int,WideHash>dd;
  for(auto&t:g.d){auto&h=gs[t.target];for(auto&tt:h.d){pulse();auto prod=sh.get(t.word,g.w-h.w,tt.word,h.w-gs[tt.target].w);cpp_int coeff=t.value*tt.value;
    for(auto x:*prod)dd[{x.word,tt.target}]+=coeff*x.value;
  }}for(auto&kv:dd)if(kv.second!=0)return false;
 }else{
  Field f{1009};unordered_map<WideKey,uint32_t,WideHash>dd;
  for(auto&t:g.d){auto&h=gs[t.target];uint32_t tv=f.frombig(t.value);for(auto&tt:h.d){pulse();uint32_t coeff=f.mul(tv,f.frombig(tt.value));auto prod=sh.get(t.word,g.w-h.w,tt.word,h.w-gs[tt.target].w);
    for(auto x:*prod){WideKey key{x.word,tt.target};dd[key]=f.add(dd[key],f.mul(coeff,f.fromint(x.value)));}
  }}for(auto&kv:dd)if(kv.second)return false;
 }return true;
}
// Retained column payloads have a shared cap across all sectors/check workers.
// RSS checks separately cover matrices, shuffles, reconstruction and scratch.
struct VerificationCacheBudget {
 atomic<uint64_t>used{0};uint64_t limit;
 explicit VerificationCacheBudget(uint64_t bytes):limit(bytes){}
 bool reserve(uint64_t bytes){auto old=used.load();for(;;){if(old>limit||bytes>limit-old)return false;if(used.compare_exchange_weak(old,old+bytes))return true;}}
 void release(uint64_t bytes){used.fetch_sub(bytes);}
};

// A deterministic rejection-only sketch of the EXACT boundary. Row identity
// is (target generator, coefficient word), which is an injective indexing of
// the usual codomain basis. No active-prime Term::residue is read here.
struct CycleRejectionFilter {
 static constexpr uint32_t prime=1009;
 const vector<Gen>&gs;const Gen*source;size_t source_size;uint64_t epoch;
 map<array<int,3>,unordered_map<WideKey,uint32_t,WideHash>>columns;
 Shuffle shuffle{300000};uint64_t used=0,limit,expanded=0,hits=0,rejected=0;shared_ptr<VerificationCacheBudget>budget;
 explicit CycleRejectionFilter(const vector<Gen>&g,uint64_t bytes=8ull<<20,shared_ptr<VerificationCacheBudget>shared_budget=nullptr)
  :gs(g),source(g.data()),source_size(g.size()),epoch(word_tables_epoch),limit(bytes),budget(move(shared_budget)){}
 ~CycleRejectionFilter(){if(budget)budget->release(used);}
 CycleRejectionFilter(const CycleRejectionFilter&)=delete;
 static uint64_t mix(uint64_t x){x+=0x9e3779b97f4a7c15ull;x=(x^(x>>30))*0xbf58476d1ce4e5b9ull;x=(x^(x>>27))*0x94d049bb133111ebull;return x^(x>>31);}
 static array<uint32_t,2>weights(uint32_t target,uint64_t word){
  uint64_t row=mix(target)^word;
  return {uint32_t(mix(row^0x243f6a8885a308d3ull)%prime),uint32_t(mix(row^0x13198a2e03707344ull)%prime)};
 }
 void validate()const{if(gs.data()!=source||gs.size()!=source_size||word_tables_epoch!=epoch)throw runtime_error("rejection filter source or word tables changed");}
 uint32_t column(unordered_map<WideKey,uint32_t,WideHash>&cache,uint32_t gid,uint64_t word,int w){
  WideKey key{gid,word};auto found=cache.find(key);if(found!=cache.end()){hits++;return found->second;}
  Field f{prime};array<uint32_t,2>sum{};auto&g=gs.at(gid);int r=w-g.w;uint64_t visited=0;
  for(auto&t:g.d){if((++visited&4095)==0)check_resources();auto coeff=f.frombig(t.value);if(!coeff)continue;int length=g.w-gs.at(t.target).w;
   for(auto x:*shuffle.get(word,r,t.word,length)){
    if((++visited&4095)==0)check_resources();auto h=weights(t.target,x.word);auto value=f.mul(coeff,f.fromint(x.value));
    for(int k=0;k<2;k++)sum[k]=f.add(sum[k],f.mul(h[k],value));
   }
  }
  expanded++;uint32_t packed=sum[0]|(sum[1]<<10);
  // Conservative map-node/bucket allowance. At capacity, recompute rather
  // than rejecting, dropping exactness, or forcing another prime pass.
  if(used+80<=limit){lock_guard<mutex>lock(allocation_mutex);auto resident=budget_bytes();
   if(resident<memory_limit&&160<=memory_limit-resident&&(!budget||budget->reserve(80))){
    try{cache.emplace(key,packed);}catch(...){if(budget)budget->release(80);throw;}used+=80;
   }
  }
  return packed;
 }
 bool may_be_cycle(const Gen&g){
  check_resources();validate();if(g.p==1)return true;auto&cache=columns[{g.w,g.s,g.p-1}];Field f{prime};array<uint32_t,2>sum{};size_t visited=0;
  for(auto&t:g.d){if((++visited&1023)==0)check_resources();auto value=f.frombig(t.value);if(!value)continue;
   auto c=column(cache,t.target,t.word,g.w);sum[0]=f.add(sum[0],f.mul(value,c&1023));sum[1]=f.add(sum[1],f.mul(value,c>>10));
  }
  bool pass=!sum[0]&&!sum[1];if(!pass)rejected++;return pass;
 }
};

// Reuse exact boundary columns across rational cycle checks. Small integer
// matrices and candidates use a rigorously bounded signed-128-bit dot product;
// larger coefficients or exhausted caches use the GMP verifier.
struct ExactVerifier {
 struct ZEntry{uint32_t row;int64_t value;};
 struct ZColumn{vector<ZEntry> entries;vector<pair<uint32_t,cpp_int>>big_entries;unsigned bits=0;};
 struct BoundaryColumns{
  Basis domain,codomain;vector<unique_ptr<ZColumn>>columns;vector<uint8_t>unsupported;
  array<mutex,64>locks;
  BoundaryColumns(const vector<Gen>&gs,int q,int w,int s):domain(gs,q,w,s),codomain(gs,q-1,w,s){check_resources(uint64_t(domain.size)*9);columns.resize(domain.size);unsupported.assign(domain.size,0);}
 };
 struct ColumnCache {
  const vector<Gen>&gs;uint64_t limit;atomic<uint64_t>used{0};shared_ptr<VerificationCacheBudget>budget;
  const Gen*source;size_t source_size;uint64_t epoch;
  mutex guard;map<array<int,3>,shared_ptr<BoundaryColumns>>boundaries;
  ColumnCache(const vector<Gen>&g,shared_ptr<VerificationCacheBudget>b):gs(g),limit(rational_verifier_cache),budget(move(b)),source(g.data()),source_size(g.size()),epoch(word_tables_epoch){}
  void validate()const{if(gs.data()!=source||gs.size()!=source_size||epoch!=word_tables_epoch)throw runtime_error("exact column cache source or word tables changed");}
  ~ColumnCache(){if(budget)budget->release(used.load());}
  shared_ptr<BoundaryColumns>boundary(int q,int w,int s){lock_guard<mutex>lock(guard);auto&entry=boundaries[{w,s,q}];if(!entry)entry=make_shared<BoundaryColumns>(gs,q,w,s);return entry;}
  bool reserve(uint64_t bytes){auto old=used.load();for(;;){if(old>limit||bytes>limit-old)return false;if(used.compare_exchange_weak(old,old+bytes))break;}
   if(budget&&!budget->reserve(bytes)){used.fetch_sub(bytes);return false;}return true;
  }
 };
 struct BoundaryData{
  shared_ptr<BoundaryColumns>shared;Basis&domain;Basis&codomain;
  vector<unique_ptr<ZColumn>>&columns;vector<uint8_t>&unsupported;
  vector<__int128>accumulator;vector<uint8_t>seen;vector<uint32_t>dirty;
  explicit BoundaryData(shared_ptr<BoundaryColumns>data):shared(move(data)),domain(shared->domain),codomain(shared->codomain),columns(shared->columns),unsupported(shared->unsupported){}
 };
 const vector<Gen>&gs;map<array<int,3>,unique_ptr<BoundaryData>>boundaries;Shuffle shuffle{300000};
 shared_ptr<ColumnCache>cache;uint64_t expanded=0,hits=0,big_checks=0,fallbacks=0;
 explicit ExactVerifier(const vector<Gen>&source,shared_ptr<VerificationCacheBudget>shared_budget=nullptr,shared_ptr<ColumnCache>shared_columns=nullptr)
  :gs(source),cache(shared_columns?move(shared_columns):make_shared<ColumnCache>(source,move(shared_budget))){if(&cache->gs!=&gs)throw runtime_error("exact column cache source mismatch");}
 ExactVerifier(const ExactVerifier&)=delete;
 ZColumn*column(BoundaryData&b,uint32_t coordinate,int w){
  // Only a column's first construction holds this shard. Once published its
  // entries never change; pointers remain valid until the context is freed.
  lock_guard<mutex>column_lock(b.shared->locks[coordinate%64]);
  if(b.columns[coordinate]){hits++;return b.columns[coordinate].get();}if(b.unsupported[coordinate]||!cache->limit)return nullptr;
  auto [gid,word]=b.domain.decode(coordinate);auto&g=gs[gid];int r=w-g.w;
  vector<pair<uint32_t,cpp_int>>raw;
  for(auto&t:g.d){int length=g.w-gs[t.target].w;if(b.codomain.offset[t.target]<0)throw runtime_error("exact verifier lost a differential target");
   for(auto x:*shuffle.get(word,r,t.word,length)){
    if((raw.size()&32767)==0){check_resources();if(uint64_t(raw.size())*sizeof(raw[0])+cache->used.load()>cache->limit){b.unsupported[coordinate]=1;return nullptr;}}
    raw.emplace_back(b.codomain.offset[t.target]+word_index[r+length][x.word],t.value*x.value);
   }
  }
  sort(raw.begin(),raw.end(),[](auto&a,auto&b){return a.first<b.first;});size_t used=0;
  for(size_t i=0;i<raw.size();i++)if(used&&raw[used-1].first==raw[i].first)raw[used-1].second+=raw[i].second;
   else{if(used!=i)raw[used]=move(raw[i]);used++;}
  raw.resize(used);auto out=make_unique<ZColumn>();
  for(auto&[row,value]:raw)if(value)out->bits=max(out->bits,abig(value).bit_index()+1);
  if(out->bits>62&&!rational_big_column_cache){b.unsupported[coordinate]=1;return nullptr;}
  if(out->bits>62){for(auto&entry:raw)if(entry.second)out->big_entries.push_back(move(entry));}
  else for(auto&[row,value]:raw)if(value)out->entries.push_back({row,value.convert_to<int64_t>()});
  uint64_t bytes=sizeof(ZColumn)+out->entries.capacity()*sizeof(ZEntry)+out->big_entries.capacity()*sizeof(out->big_entries[0]);
  for(auto&entry:out->big_entries)bytes+=entry.second.allocated_bytes();
  {lock_guard<mutex>lock(allocation_mutex);auto resident=budget_bytes();
   if(resident>=memory_limit||bytes>memory_limit-resident||!cache->reserve(bytes)){b.unsupported[coordinate]=1;return nullptr;}
   b.columns[coordinate]=move(out);
  }expanded++;return b.columns[coordinate].get();
 }
 bool check(const Gen&g){check_resources();cache->validate();if(g.p==1)return true;auto fallback=[&](){fallbacks++;return verify_one(gs,g,shuffle,false)&&verify_one(gs,g,shuffle,true);};
  unsigned input_bits=0;for(auto&t:g.d)if(t.value)input_bits=max(input_bits,abig(t.value).bit_index()+1);
  if(input_bits>61&&!rational_big_column_cache)return fallback();
  int q=g.p-1;array<int,3>key{g.w,g.s,q};if(!boundaries.count(key))boundaries[key]=make_unique<BoundaryData>(cache->boundary(q,g.w,g.s));auto&b=*boundaries[key];
  struct Input{ZColumn*column;const cpp_int*value;};vector<Input>inputs;inputs.reserve(g.d.size());unsigned matrix_bits=0;
  for(auto&t:g.d){auto index=b.domain.offset[t.target];if(index<0)throw runtime_error("exact verifier basis mismatch");auto coordinate=uint64_t(index)+word_index[g.w-gs[t.target].w][t.word];auto*c=column(b,coordinate,g.w);if(!c)return fallback();matrix_bits=max(matrix_bits,c->bits);inputs.push_back({c,&t.value});}
  unsigned sum_bits=0;uint64_t count=inputs.size();for(uint64_t n=count?count-1:0;n;n>>=1)sum_bits++;
  if(input_bits>61||matrix_bits>62||input_bits+matrix_bits+sum_bits>125){
   if(!rational_big_column_cache)return fallback();big_checks++;unordered_map<uint32_t,cpp_int>sum;uint64_t visited=0;
   for(auto input:inputs){auto*c=input.column;
    for(auto&e:c->entries){if((++visited&8191)==0)check_resources();sum[e.row].addmul_i64(*input.value,e.value);}
    for(auto&e:c->big_entries){if((++visited&8191)==0)check_resources();sum[e.first].addmul(*input.value,e.second);}
   }for(auto&entry:sum)if(entry.second)return false;return true;
  }
  if(b.accumulator.empty()&&b.codomain.size){lock_guard<mutex>lock(allocation_mutex);check_resources(uint64_t(b.codomain.size)*17);b.accumulator.assign(b.codomain.size,0);b.seen.assign(b.codomain.size,0);}
  uint64_t visited=0;for(auto input:inputs){int64_t value=input.value->convert_to<int64_t>();for(auto e:input.column->entries){
   if((++visited&8191)==0)check_resources();if(!b.seen[e.row]){b.seen[e.row]=1;b.dirty.push_back(e.row);}b.accumulator[e.row]+=__int128(value)*e.value;
  }}
  bool correct=true;for(auto row:b.dirty){correct&=b.accumulator[row]==0;b.accumulator[row]=0;b.seen[row]=0;}b.dirty.clear();return correct;
 }
};

struct CertificationContext {
 struct Worker {
  ExactVerifier exact;CycleRejectionFilter filter;
  explicit Worker(const vector<Gen>&gs,shared_ptr<VerificationCacheBudget>budget,shared_ptr<ExactVerifier::ColumnCache>columns)
   :exact(gs,budget,columns),filter(gs,min<uint64_t>(8ull<<20,rational_verifier_cache),budget){}
 };
 const vector<Gen>&gs;shared_ptr<VerificationCacheBudget>budget;shared_ptr<ExactVerifier::ColumnCache>columns;vector<unique_ptr<Worker>>workers;
 explicit CertificationContext(const vector<Gen>&source,shared_ptr<VerificationCacheBudget>shared_budget=nullptr):gs(source),budget(move(shared_budget)),columns(make_shared<ExactVerifier::ColumnCache>(source,budget)){}
 void prepare(int count){while(workers.size()<unsigned(count))workers.push_back(make_unique<Worker>(gs,budget,columns));}
};

bool certify_reconstruction(const vector<Gen>&gs,vector<CrtCycle>&cs,const cpp_int&M,vector<uint8_t>&done,vector<Gen>&out,CertificationContext*retained=nullptr,int check_workers=1){
 if(done.empty()){done.assign(cs.size(),0);out.resize(cs.size());}
 size_t already=count(done.begin(),done.end(),1);atomic<size_t>accepted(0),visited(0),next(0),reconstructed(0),rejected(0),exact_checks(0);
 int maxdb=(M.bit_index()-1)/2;vector<int>dbits{0,4,8,12,16,24,32,48,maxdb};
 // Preserve the historical attempt order, but never check an identical bound
 // twice (maxdb can equal an earlier fixed bound).
 vector<int>unique;for(int d:dbits)if(d<=maxdb&&find(unique.begin(),unique.end(),d)==unique.end())unique.push_back(d);dbits=move(unique);
 CertificationContext local(gs);auto&context=retained?*retained:local;
 if(&context.gs!=&gs)throw runtime_error("rational certification context source mismatch");
 check_workers=max<int>(1,min<size_t>(check_workers,max<size_t>(1,cs.size()-already)));
 // Immutable boundary columns are shared; accumulators, sketches and shuffle
 // caches are private. Further workers obey the process worker and RSS caps.
 auto resident=budget_bytes(),room=resident>=memory_limit?0:memory_limit-resident;
 check_workers=min<int>(check_workers,max<uint64_t>(1,room/(96ull<<20)));context.prepare(check_workers);
 uint64_t old_expanded=0,old_hits=0,old_big=0,old_fallbacks=0;
 for(auto&w:context.workers){old_expanded+=w->exact.expanded;old_hits+=w->exact.hits;old_big+=w->exact.big_checks;old_fallbacks+=w->exact.fallbacks;}
 auto started=Clock::now();progress_phase("rational reconstruction and exact cycles",cs.size());progress_certified(already,cs.size());auto*parent_progress=current_progress;
 parallel_for(check_workers,check_workers,[&](size_t worker){
  struct BorrowProgress{WorkerProgress*previous;explicit BorrowProgress(WorkerProgress*p):previous(current_progress){current_progress=p;}~BorrowProgress(){current_progress=previous;}}borrow(parent_progress);
  auto&verifier=context.workers[worker]->exact;auto&filter=context.workers[worker]->filter;
  for(;;){size_t i=next.fetch_add(1);if(i>=cs.size())break;check_resources();if(!done[i]){
   for(int d:dbits){Gen g;if(!reconstruct_one(gs,cs[i],M,d,g))continue;reconstructed++;
    if(rational_rejection_filter&&!filter.may_be_cycle(g)){rejected++;continue;}exact_checks++;
    if(verifier.check(g)){
     out[i]=move(g);done[i]=1;cs[i].v.clear();cs[i].v.shrink_to_fit();accepted++;break;
    }
   }
  }progress_count(visited.fetch_add(1)+1);progress_certified(already+accepted.load(),cs.size());}
 });
 size_t total=already+accepted.load();uint64_t expanded=0,hits=0,big=0,fallbacks=0,payload=context.columns->used.load();
 for(auto&w:context.workers){expanded+=w->exact.expanded;hits+=w->exact.hits;big+=w->exact.big_checks;fallbacks+=w->exact.fallbacks;payload+=w->filter.used;}
 logline("certified_cycle_maps="+to_string(total)+"/"+to_string(cs.size())+" newly_certified="+to_string(accepted.load())+" modulus_bits="+to_string(M.bit_index()+1));
 logline("Q_CHECK seconds="+to_string(elapsed(started))+" workers="+to_string(check_workers)+" reconstructed="+to_string(reconstructed.load())+" filter_rejected="+to_string(rejected.load())+" exact_checks="+to_string(exact_checks.load())+" column_builds="+to_string(expanded-old_expanded)+" column_hits="+to_string(hits-old_hits)+" big_checks="+to_string(big-old_big)+" fallback_checks="+to_string(fallbacks-old_fallbacks)+" retained_column_MiB="+to_string(payload/1048576.));
 return total==cs.size();
}

#endif
bool is_prime(uint32_t p){if(p<2)return false;if(!(p&1))return p==2;for(uint32_t i=3;uint64_t(i)*i<=p;i+=2)if(p%i==0)return false;return true;}
vector<uint32_t> primes(){vector<uint32_t> out;for(uint32_t p=2147483647;out.size()<unsigned(reconstruction_primes)&&p>2;p-=2)if(is_prime(p))out.push_back(p);return out;}
