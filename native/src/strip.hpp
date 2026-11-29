#pragma once
#include "engine.hpp"
#include "unshuffle.hpp"
inline string matrix_method="columns";
// A fixed terminal query only needs this many resolution degrees. Ordinary
// continuation keeps the default; target-only checkpoints use a separate key.
inline int resolution_degree_cap=numeric_limits<int>::max();
inline thread_local bool zero_rank_only=false;
inline thread_local int64_t zero_proper_budget=-1;
// Retain precisely the generators with weight - resolution_degree <= cutoff.
// Their differential targets satisfy the same bound. New generators in this
// strip can be computed without ever constructing the discarded generators.
struct StripStats {uint32_t max_rows=0,max_cols=0;uint64_t max_pivots=0;};
thread_local StripStats strip_stats;
#ifdef HUR_EQUIVARIANT_CONTINUATION
struct ChainOracle {
 virtual vector<Entry>coordinates(const Gen&cycle)const=0;
 virtual vector<Entry>coordinates_image(const Gen&cycle,uint32_t,uint32_t)const{return coordinates(cycle);}
 virtual bool exact_action(uint32_t,uint32_t,vector<Entry>&)const{return false;}
 virtual bool protected_summand(uint32_t)const{return false;}
 virtual vector<uint32_t>section_group()const{return {0};}
 virtual~ChainOracle()=default;
};
struct SymStage {int p,w,s;vector<uint32_t>free,pivot_columns;uint32_t domain_columns=0;vector<vector<Entry>>matrix;shared_ptr<RowQuotient>quotient;shared_ptr<ChainOracle>oracle;};
inline thread_local vector<SymStage>*symmetry_trace=nullptr;
inline thread_local bool symmetry_quotient_needed=true;
inline void capture_symmetry_stage(int p,int w,int s,const vector<uint32_t>&free,vector<vector<Entry>>matrix,const Echelon*current){
 if(!symmetry_trace)return;SymStage stage{p,w,s,free,{},current?current->ncols:0,move(matrix)};
 if(current)for(uint32_t j=0;j<current->ncols;j++)if(current->pivot[j]>=0)stage.pivot_columns.push_back(current->inverse_column_order[j]);
 if(current&&current->capture_quotient)stage.quotient=current->row_quotient();
 symmetry_trace->push_back(move(stage));
}
#endif

bool strip_window_state=false;

// Dense probes discover missing equations. Individual homology cycles are
// usually sparse: check their residuals through a lazily built column index
// rather than scanning every unselected row for every cycle. Selected rows
// only accumulate, so this index stays valid after another adaptive pass.
class InitialResidual {
 struct Incidence{uint32_t row,value;};
 const vector<vector<Entry>>&rows;const vector<uint32_t>&order;
 const vector<uint8_t>&used;uint32_t ncols;Field f;size_t batch;
 vector<uint64_t>offset;vector<Incidence>entries;
 vector<uint32_t>sum,dirty,dense_scratch;vector<uint8_t>seen;
 bool attempted=false;
 bool transpose(){
  if(attempted)return !offset.empty();attempted=true;uint64_t count=0;
  for(auto j:order)if(!used[j])count+=rows[j].size();
  uint64_t bytes=count*sizeof(Incidence)+uint64_t(ncols+1)*16+uint64_t(rows.size())*9;
  auto current=resident_bytes();
  // Prefer the row scan when an additional sparse index would pressure RAM.
  if(bytes>(128ull<<20)||current>=memory_limit||bytes>(memory_limit-current)/2)return false;
  {lock_guard<mutex>lock(allocation_mutex);check_resources(bytes);offset.assign(uint64_t(ncols)+1,0);entries.resize(count);sum.assign(rows.size(),0);seen.assign(rows.size(),0);}
  for(auto j:order)if(!used[j])for(auto x:rows[j])offset[x.col+1]++;
  for(uint32_t i=0;i<ncols;i++)offset[i+1]+=offset[i];auto at=offset;
  for(auto j:order)if(!used[j])for(auto x:rows[j])entries[at[x.col]++]={j,x.value};
  return true;
 }
public:
 InitialResidual(const vector<vector<Entry>>&matrix,const vector<uint32_t>&ordering,
                 const vector<uint8_t>&selected,uint32_t columns,Field field,size_t limit=4096)
  :rows(matrix),order(ordering),used(selected),ncols(columns),f(field),batch(limit){}
 vector<uint32_t>dense(const vector<uint32_t>&v)const{
  vector<uint32_t>bad;progress_phase("omitted equation rows",order.size());size_t visited=0;
  for(auto j:order){if((visited++&1023)==0)progress_count(visited);if(used[j])continue;uint32_t z=0;for(auto x:rows[j])if(v[x.col])z=f.add(z,f.mul(x.value,v[x.col]));
   if(z){bad.push_back(j);if(bad.size()==batch)break;}}
  return bad;
 }
 vector<uint32_t>sparse(const vector<Entry>&v){
  if(v.empty())return {};
  if(v.size()>ncols/4||!transpose()){
   dense_scratch.assign(ncols,0);for(auto x:v)dense_scratch[x.col]=x.value;return dense(dense_scratch);
  }
  for(auto x:v)for(uint64_t i=offset[x.col];i<offset[x.col+1];i++){
   auto e=entries[i];if(used[e.row])continue;
   if(!seen[e.row]){seen[e.row]=1;dirty.push_back(e.row);}sum[e.row]=f.add(sum[e.row],f.mul(e.value,x.value));
  }
  vector<uint32_t>bad;
  for(auto j:dirty){if(sum[j]&&bad.size()<batch)bad.push_back(j);sum[j]=0;seen[j]=0;}
  dirty.clear();return bad;
 }
};

void trim_strip_window(vector<Gen>&gs,int completed,int cutoff){
 int first=completed-cutoff-1;if(first<=0)return;
 vector<int32_t>mapping(gs.size(),-1);vector<Gen>kept;
 for(size_t i=0;i<gs.size();i++)if(gs[i].p>=first){mapping[i]=kept.size();kept.push_back(move(gs[i]));}
 for(auto&g:kept){if(g.p==first){vector<Term>().swap(g.d);continue;}
  for(auto&t:g.d){if(mapping[t.target]<0)throw runtime_error("active strip window lost a differential target");t.target=mapping[t.target];}}
 gs=move(kept);strip_window_state=true;
}

vector<vector<Entry>> strip_matrix_reference(const vector<Gen>&gs,const Basis&domain,
 const Basis&codomain,const vector<uint32_t>&ids,int w,Field f,Shuffle&sh){
 vector<int32_t>keep(codomain.size,-1);for(uint32_t i=0;i<ids.size();i++)keep[ids[i]]=i;
 check_resources(uint64_t(ids.size())*sizeof(vector<Entry>)+uint64_t(domain.size)*8);vector<vector<Entry>>mat(ids.size());
 progress_phase("matrix columns",domain.size);
 for(auto block:domain.blocks)for(uint32_t prefix=0;prefix<block.size;prefix++){
  if((prefix&1023)==0){check_resources();progress_count(block.offset+prefix);}uint64_t a=sector_word(block.r,block.s,prefix);uint32_t col=block.offset+prefix;auto&g=gs[block.gid];
  for(auto&t:boundary_terms(gs,block.gid)){
   int length=g.w-gs[t.target].w;if(block.r+length>=int(pw.size()))throw runtime_error("word bound exceeded");
   if(codomain.offset[t.target]<0)throw runtime_error("differential left the strip");
   for(auto x:*sh.get(a,block.r,t.word,length)){
    int32_t row=keep[codomain.offset[t.target]+word_index[block.r+length][x.word]];if(row<0)continue;
    uint32_t value=f.mul(t.residue,f.fromint(x.value));auto&r=mat[row];
    if(!r.empty()&&r.back().col==col){r.back().value=f.add(r.back().value,value);if(!r.back().value)r.pop_back();}
    else if(value)r.push_back({col,value});
   }
  }
 }
 progress_count(domain.size);
 strip_stats.max_rows=max<uint32_t>(strip_stats.max_rows,mat.size());
 strip_stats.max_cols=max(strip_stats.max_cols,domain.size);return mat;
}

struct MatrixSelection {
 struct Row {uint32_t target;uint64_t word;int length;};
 vector<Row>rows;vector<uint8_t>targets;
 MatrixSelection(const vector<Gen>&gs,const Basis&codomain,const vector<uint32_t>&ids,int w,bool need_rows=true):targets(gs.size()){
  if(!need_rows&&ids.size()==codomain.size){bool full=true;for(uint32_t j=0;j<ids.size();j++)if(ids[j]!=j){full=false;break;}if(full){for(auto b:codomain.blocks)targets[b.gid]=1;return;}}
  if(need_rows)rows.reserve(ids.size());for(auto id:ids){auto [target,word]=codomain.decode(id);targets[target]=1;if(need_rows)rows.push_back({target,word,w-gs[target].w});}
 }
};

vector<vector<Entry>>strip_matrix_columns(const vector<Gen>&gs,const Basis&domain,
 const Basis&codomain,const vector<uint32_t>&ids,int w,Field f,Shuffle&sh,const MatrixSelection&selected){
 vector<int32_t>keep(codomain.size,-1);for(uint32_t i=0;i<ids.size();i++)keep[ids[i]]=i;
 check_resources(uint64_t(ids.size())*sizeof(vector<Entry>));
 auto mat=ordered_matrix_columns(domain.size,ids.size(),"projected matrix columns",f,[&](uint32_t col,auto emit){
  auto [gid,word]=domain.decode(col);auto&g=gs[gid];int r=w-g.w;auto&shuffle=sector_shuffle();
  for(const auto&t:boundary_terms(gs,gid))if(selected.targets[t.target]&&t.residue){int length=g.w-gs[t.target].w;
   if(r+length>=int(pw.size())||codomain.offset[t.target]<0)throw runtime_error("projected differential left the strip");
   uint32_t base=uint32_t(codomain.offset[t.target]);
   int wl=r+length;
   const uint32_t*dense_idx=word_tables->dense[wl]?word_tables->dense[wl]->index.data():nullptr;
   for(auto x:*shuffle.get(word,r,t.word,length)){
    uint32_t idx=dense_idx?dense_idx[x.word]:word_tables->index(wl,x.word);
    int32_t row=keep[base+idx];
    if(row>=0)emit(uint32_t(row),f.mul(t.residue,f.fromint(x.value)));
   }
  }
 });
 progress_count(domain.size);return mat;
}

vector<vector<Entry>>strip_matrix_rows(const vector<Gen>&gs,const Basis&domain,
 const vector<uint32_t>&ids,int w,Field f,const MatrixSelection&selected){
 struct Source{uint32_t gid,value;};
 unordered_map<WideKey,vector<Source>,WideHash>reverse;vector<uint32_t>lengths(gs.size());uint64_t indexed=0;
 progress_phase("reverse differential index",domain.blocks.size());size_t done=0;
 for(auto block:domain.blocks){auto&g=gs[block.gid];if((done++&31)==0){progress_count(done);check_resources();}
  for(auto&t:boundary_terms(gs,block.gid))if(selected.targets[t.target]&&t.residue){int length=g.w-gs[t.target].w;
   if(length<=0||length>=32)throw runtime_error("reverse differential requires positive word lengths below 32");
   reverse[{word_offsets[length]+t.word,t.target}].push_back({block.gid,uint32_t(t.residue)});lengths[t.target]|=uint32_t(1)<<length;
   if((++indexed&262143)==0)check_resources();
  }
 }
 check_resources(uint64_t(ids.size())*sizeof(vector<Entry>));vector<vector<Entry>>mat(ids.size());
 progress_phase("unshuffle matrix rows",ids.size());
 parallel_for(ids.size(),internal_workers(),[&](size_t row){auto&unshuffle=sector_unshuffle();
  if((row&127)==0){check_resources();progress_count(row);}auto item=selected.rows[row];auto mask=lengths[item.target];auto&out=mat[row];
  while(mask){int length=__builtin_ctz(mask);mask&=mask-1;int r=item.length-length;if(r<=0)continue;
   for(auto term:*unshuffle.get(item.word,item.length,r)){
    auto found=reverse.find({word_offsets[length]+term.right,item.target});if(found==reverse.end())continue;
    auto local=word_index[r][term.left],coefficient=f.fromint(term.value);
    for(auto source:found->second)out.push_back({uint32_t(domain.offset[source.gid])+local,f.mul(source.value,coefficient)});
   }
  }
  sort(out.begin(),out.end(),[](auto a,auto b){return a.col<b.col;});size_t used=0;
  for(auto entry:out){if(used&&out[used-1].col==entry.col)out[used-1].value=f.add(out[used-1].value,entry.value);else out[used++]=entry;}
  size_t nonzero=0;for(size_t i=0;i<used;i++)if(out[i].value)out[nonzero++]=out[i];out.resize(nonzero);
  });
 progress_count(ids.size());return mat;
}

vector<vector<Entry>>strip_matrix(const vector<Gen>&gs,const Basis&domain,
 const Basis&codomain,const vector<uint32_t>&ids,int w,Field f,Shuffle&sh){
 hur_profile::Scope profile(hur_profile::matrix);
 if(matrix_method=="reference")return strip_matrix_reference(gs,domain,codomain,ids,w,f,sh);
 strip_stats.max_rows=max<uint32_t>(strip_stats.max_rows,ids.size());strip_stats.max_cols=max(strip_stats.max_cols,domain.size);
 if(ids.empty()||!domain.size)return vector<vector<Entry>>(ids.size());
 auto started=Clock::now();MatrixSelection selected(gs,codomain,ids,w,matrix_method=="rows"||matrix_method=="auto"||matrix_method=="checked");bool use_rows=matrix_method=="rows"||matrix_method=="checked";
 if(matrix_method=="auto"){
  // Upper bounds for the number of signed shuffle/unshuffle summands. A row
  // query also pays for a reverse-index lookup and sorting, so be conservative.
  static const auto binomial=[](){array<array<double,33>,33>table{};for(int n=0;n<=32;n++){table[n][0]=table[n][n]=1;for(int r=1;r<n;r++)table[n][r]=table[n-1][r-1]+table[n-1][r];}return table;}();
  auto choose=[&](int n,int r){return binomial[n][r];};
  double column_work=0,index_work=0,row_work=0;bool admissible=true;vector<uint32_t>lengths(gs.size());
  for(auto block:domain.blocks)for(auto&t:boundary_terms(gs,block.gid))if(selected.targets[t.target]&&t.residue){int length=gs[block.gid].w-gs[t.target].w;column_work+=block.size*choose(block.r+length,length);index_work++;if(length>0&&length<32)lengths[t.target]|=uint32_t(1)<<length;}
  for(auto item:selected.rows){auto mask=lengths[item.target];while(mask){int length=__builtin_ctz(mask);mask&=mask-1;if(length<item.length){auto count=choose(item.length,length);row_work+=count;if(count>1000000)admissible=false;}}}
  use_rows=admissible&&index_work+row_work*8<column_work;
 }
 auto mat=use_rows?strip_matrix_rows(gs,domain,ids,w,f,selected):strip_matrix_columns(gs,domain,codomain,ids,w,f,sh,selected);
 if(matrix_method=="checked"){
  auto reference=strip_matrix_reference(gs,domain,codomain,ids,w,f,sh);
  if(mat.size()!=reference.size())throw runtime_error("reverse matrix row count differs");
  for(size_t i=0;i<mat.size();i++){if(mat[i].size()!=reference[i].size())throw runtime_error("reverse matrix support differs");for(size_t j=0;j<mat[i].size();j++)if(mat[i][j].col!=reference[i][j].col||mat[i][j].value!=reference[i][j].value)throw runtime_error("reverse matrix coefficient differs");}
 }
 if(elapsed(started)>0.5)logline("MATRIX method="+string(use_rows?"rows":"columns")+" shape="+to_string(ids.size())+"x"+to_string(domain.size)+" seconds="+to_string(elapsed(started)));
 return mat;
}

#include "streaming_initial.hpp"
#include "minfill_initial.hpp"

// At a final query weight, ranks suffice: no new differential maps are needed.
// Full elimination of the first boundary replaces adaptive cycle verification.
// Projection onto free kernel coordinates preserves the next boundary's rank.
SectorResult strip_sector_counts_full(const vector<Gen>&gs,int w,int s,int cutoff,Field f){
 int first_p=max(1,w-cutoff),first_q=first_p-1;map<int,unique_ptr<Basis>>bases;
 for(int q=max(0,first_q-1);q<w;q++)bases[q]=make_unique<Basis>(gs,q,w,s);
 auto basis=[&](int q)->Basis&{return *bases.at(q);};auto&shuffle=sector_shuffle();
 vector<uint32_t>free(basis(first_q).size);iota(free.begin(),free.end(),0);
 if(first_q>0){vector<uint32_t>rows(basis(first_q-1).size);iota(rows.begin(),rows.end(),0);auto matrix=strip_matrix(gs,basis(first_q),basis(first_q-1),rows,w,f,shuffle);Echelon e(f,basis(first_q).size);e.eliminate(matrix,rows,"rank-only initial w="+to_string(w)+" s="+to_string(s));free=e.freecols();}
 SectorResult result;result.beta.assign(cutoff+1,0);
 for(int p=first_p;p<=w&&p<=resolution_degree_cap;p++){
  if(p==w){result.beta[w-p]=free.size();break;}
  auto matrix=strip_matrix(gs,basis(p),basis(p-1),free,w,f,shuffle);Echelon e(f,basis(p).size);e.eliminate(matrix,free,"rank-only next w="+to_string(w)+" s="+to_string(s)+" p="+to_string(p));
  result.beta[w-p]=free.size()-e.rows.size();free=e.freecols();
 }
 return result;
}

SectorResult strip_sector_plain(const vector<Gen>&gs,int w,int s,int cutoff,Field f,shared_ptr<Echelon>supplied_initial=nullptr,bool counts_only=false){
#ifdef HUR_EQUIVARIANT_CONTINUATION
 if(symmetry_trace)symmetry_trace->clear();
#endif
 int first_p=max(1,w-cutoff),first_q=first_p-1;
 map<int,unique_ptr<Basis>>bases;
 for(int q=max(0,first_q-1);q<w;q++)bases[q]=make_unique<Basis>(gs,q,w,s);
 auto basis=[&](int q)->Basis&{return *bases.at(q);};auto&sh=sector_shuffle();
 vector<uint32_t>free(basis(first_q).size);iota(free.begin(),free.end(),0);
 shared_ptr<Echelon>previous=move(supplied_initial);
 if(first_q>0){
  if(!previous){
  vector<uint32_t>rows(basis(first_q-1).size);iota(rows.begin(),rows.end(),0);
  auto mat=strip_matrix(gs,basis(first_q),basis(first_q-1),rows,w,f,sh);
  previous=make_unique<Echelon>(f,basis(first_q).size);
  auto stage=Clock::now();previous->eliminate(mat,rows,"strip initial w="+to_string(w)+" s="+to_string(s)+" p="+to_string(first_q));strip_stats.max_pivots=max(strip_stats.max_pivots,previous->nnz);
  if(elapsed(stage)>1)logline("strip_stage w="+to_string(w)+" s="+to_string(s)+" p="+to_string(first_q)+" shape="+to_string(mat.size())+"x"+to_string(basis(first_q).size)+" rank="+to_string(previous->rows.size())+" seconds="+to_string(elapsed(stage)));
  }
  free=previous->freecols();if(!counts_only&&!zero_rank_only)previous->prepare_kernel_lifts();
 }
 SectorResult result;result.beta.assign(cutoff+1,0);
 for(int p=first_p;p<=w&&p<=resolution_degree_cap;p++){
  unique_ptr<Echelon>current;vector<uint32_t>independent;
#ifdef HUR_EQUIVARIANT_CONTINUATION
  vector<vector<Entry>>captured_matrix;
#endif
  if(p<w){
   auto mat=strip_matrix(gs,basis(p),basis(p-1),free,w,f,sh);
   current=make_unique<Echelon>(f,basis(p).size);
#ifdef HUR_EQUIVARIANT_CONTINUATION
   current->capture_quotient=symmetry_trace&&symmetry_quotient_needed&&getenv("HUR_DIRECT_QUOTIENT");
#endif
   auto stage=Clock::now();current->eliminate(mat,free,"strip next w="+to_string(w)+" s="+to_string(s)+" p="+to_string(p));
   if(elapsed(stage)>1)logline("strip_stage w="+to_string(w)+" s="+to_string(s)+" p="+to_string(p)+" shape="+to_string(mat.size())+"x"+to_string(basis(p).size)+" rank="+to_string(current->rows.size())+" seconds="+to_string(elapsed(stage)));
   strip_stats.max_pivots=max(strip_stats.max_pivots,current->nnz);independent=current->independent;
#ifdef HUR_EQUIVARIANT_CONTINUATION
   if(symmetry_trace&&symmetry_quotient_needed&&!current->capture_quotient)captured_matrix=move(mat);
#endif
  }
  vector<uint8_t>isindependent(basis(p-1).size);for(auto j:independent)isindependent[j]=1;
  vector<uint32_t>surviving;for(auto j:free)if(!isindependent[j])surviving.push_back(j);
  result.beta[w-p]=surviving.size();
  if(zero_rank_only)return result;
  if(!counts_only){
#ifdef HUR_EQUIVARIANT_CONTINUATION
  if(!surviving.empty())capture_symmetry_stage(p,w,s,free,move(captured_matrix),current.get());
#endif
  progress_phase("homology cycle lifts",surviving.size());size_t lifted=0;
  int lift_workers=getenv("HUR_SPARSE_BITMAP")?internal_workers():1;
  if(previous&&lift_workers>1&&surviving.size()>1){size_t offset=result.cycles.size();result.cycles.resize(offset+surviving.size());auto slot=current_progress;atomic<size_t>done{0};
   parallel_for(surviving.size(),lift_workers,[&](size_t i){auto j=surviving[i];result.cycles[offset+i]={p,w,s,j,previous->lift(j)};auto count=done.fetch_add(1)+1;if(slot&&(count&127)==0){lock_guard<mutex>lock(slot->guard);slot->done=count;}});
  }else for(auto j:surviving){if((lifted++&127)==0)progress_count(lifted);auto v=previous?previous->lift(j):vector<Entry>{{j,1}};result.cycles.push_back({p,w,s,j,move(v)});}
  }
  previous.reset();if(current){free=current->freecols();if(!counts_only){current->prepare_kernel_lifts();previous=move(current);}}
 }
 return result;
}

// Incrementally select equations for the first kernel. Random kernel probes
// suggest missing equations; final verification of ALL new homology cycles
// makes the answer exact, regardless of the probes' random choices.
SectorResult strip_sector_adaptive(const vector<Gen>&gs,int w,int s,int cutoff,Field f,bool counts_only=false){
 int first_p=max(1,w-cutoff),first_q=first_p-1;
 if(!first_q)return counts_only?strip_sector_counts_full(gs,w,s,cutoff,f):strip_sector_plain(gs,w,s,cutoff,f);
 if(getenv("HUR_MINFILL_INITIAL")){
  Basis domain(gs,first_q,w,s),codomain(gs,first_q-1,w,s);vector<uint32_t>ids(codomain.size);iota(ids.begin(),ids.end(),0);auto matrix=strip_matrix(gs,domain,codomain,ids,w,f,sector_shuffle());auto initial=minfill_initial_space(move(matrix),ids,domain.size,f);strip_stats.max_pivots=max(strip_stats.max_pivots,initial->nnz);return strip_sector_plain(gs,w,s,cutoff,f,move(initial),counts_only);
 }
 if(getenv("HUR_STREAM_INITIAL")&&!sparse_column_order&&!getenv("HUR_COLUMN_ORDER")&&!getenv("HUR_HENSEL")){
  Basis domain(gs,first_q,w,s),codomain(gs,first_q-1,w,s);auto initial=stream_initial_space(gs,domain,codomain,w,f);strip_stats.max_pivots=max(strip_stats.max_pivots,initial->nnz);return strip_sector_plain(gs,w,s,cutoff,f,move(initial),counts_only);
 }
 map<int,unique_ptr<Basis>>bases;for(int q=first_q-1;q<w;q++)bases[q]=make_unique<Basis>(gs,q,w,s);
 auto basis=[&](int q)->Basis&{return *bases.at(q);};auto&sh=sector_shuffle();auto started=Clock::now();
 vector<uint32_t>all_rows(basis(first_q-1).size);iota(all_rows.begin(),all_rows.end(),0);
 auto full=strip_matrix(gs,basis(first_q),basis(first_q-1),all_rows,w,f,sh);
 vector<uint32_t>order;for(uint32_t i=0;i<full.size();i++)if(!full[i].empty())order.push_back(i);
 stable_sort(order.begin(),order.end(),[&](auto a,auto b){return full[a].size()<full[b].size();});
 vector<uint8_t>used(full.size());auto initial=make_shared<Echelon>(f,basis(first_q).size);
 size_t adaptive_batch=0;
 auto append=[&](const vector<uint32_t>&ids){vector<uint32_t>new_ids;
  for(auto j:ids)if(!used[j]){used[j]=1;new_ids.push_back(j);}
  if(!new_ids.empty())initial->eliminate(full,new_ids,"adaptive initial w="+to_string(w)+" s="+to_string(s)+" batch="+to_string(++adaptive_batch),true);
 };
 size_t budget=min<size_t>(order.size(),basis(first_q).size+32);append(vector<uint32_t>(order.begin(),order.begin()+budget));
#ifdef HUR_S7_RUN
 if(group->order==5040||order.size()>100000){
  certify_initial_space(*initial,full,order,used);strip_stats.max_pivots=max(strip_stats.max_pivots,initial->nnz);vector<vector<Entry>>().swap(full);bases.clear();vector<uint32_t>().swap(all_rows);vector<uint32_t>().swap(order);vector<uint8_t>().swap(used);return strip_sector_plain(gs,w,s,cutoff,f,move(initial),counts_only);
 }
#endif
 uint64_t random=20261026ull+uint64_t(w)*1234567+s;
 auto next_random=[&](){random^=random<<13;random^=random>>7;random^=random<<17;return uint32_t(random%f.p);};
 InitialResidual residual(full,order,used,basis(first_q).size,f);
 for(size_t iteration=0;;iteration++){
#ifdef HUR_EQUIVARIANT_CONTINUATION
  if(symmetry_trace)symmetry_trace->clear();
#endif
  vector<uint32_t>v(basis(first_q).size);
  for(uint32_t j=0;j<v.size();j++)if(initial->pivot[j]<0)v[j]=next_random();
  for(uint32_t j=v.size();j-->0;)if(initial->pivot[j]>=0){uint32_t sum=0;auto&row=initial->rows[initial->pivot[j]];
   for(size_t k=1;k<row.size();k++)sum=f.add(sum,f.mul(row[k].value,v[row[k].col]));v[j]=sum?f.p-sum:0;}
  vector<uint32_t>original(v.size());for(uint32_t j=0;j<v.size();j++)original[initial->inverse_column_order[j]]=v[j];
  progress_phase("adaptive probe pass="+to_string(iteration+1));auto bad=residual.dense(original);if(!bad.empty()){append(bad);continue;}
  if(!zero_rank_only)initial->dependencies();vector<uint32_t>free=initial->freecols();shared_ptr<Echelon>previous=initial;
  SectorResult result;result.beta.assign(cutoff+1,0);vector<uint32_t>missing;
  for(int p=first_p;p<=w&&p<=resolution_degree_cap;p++){
   shared_ptr<Echelon>current;vector<uint32_t>independent;
#ifdef HUR_EQUIVARIANT_CONTINUATION
   vector<vector<Entry>>captured_matrix;
#endif
   if(p<w){auto mat=strip_matrix(gs,basis(p),basis(p-1),free,w,f,sh);current=make_shared<Echelon>(f,basis(p).size);
    current->eliminate(mat,free,"adaptive next w="+to_string(w)+" s="+to_string(s)+" p="+to_string(p));independent=current->independent;
    strip_stats.max_pivots=max(strip_stats.max_pivots,current->nnz);
#ifdef HUR_EQUIVARIANT_CONTINUATION
    if(symmetry_trace)captured_matrix=move(mat);
#endif
   }
   vector<uint8_t>isindependent(basis(p-1).size);for(auto j:independent)isindependent[j]=1;
   if(counts_only&&zero_rank_only&&p==first_p&&zero_proper_budget>=0&&free.size()-independent.size()<=uint64_t(zero_proper_budget)){result.beta[w-p]=free.size()-independent.size();return result;}
   if(zero_rank_only&&p==first_p)initial->dependencies();
   progress_phase("homology cycle lifts p="+to_string(p),free.size());size_t lifted=0;
   for(auto j:free){if((lifted++&127)==0)progress_count(lifted);if(isindependent[j])continue;result.beta[w-p]++;if(counts_only&&p!=first_p)continue;auto cycle=previous->lift(j);
    if(counts_only){auto more=residual.sparse(cycle);missing.insert(missing.end(),more.begin(),more.end());if(missing.size()>=4096)break;}
    else result.cycles.push_back({p,w,s,j,move(cycle)});
   }
#ifdef HUR_EQUIVARIANT_CONTINUATION
   if(result.beta[w-p])capture_symmetry_stage(p,w,s,free,move(captured_matrix),current.get());
#endif
   if(counts_only&&!missing.empty())break;
   previous.reset();if(current){free=current->freecols();if(!counts_only){current->prepare_kernel_lifts();previous=move(current);}}
  }
  if(!counts_only)for(auto&c:result.cycles)if(c.p==first_p){
   auto more=residual.sparse(c.v);missing.insert(missing.end(),more.begin(),more.end());if(missing.size()>=4096)break;}
  if(!missing.empty()){append(missing);continue;}
  strip_stats.max_pivots=max(strip_stats.max_pivots,initial->nnz);
  if(elapsed(started)>0.1)logline("adaptive_initial w="+to_string(w)+" s="+to_string(s)+" p="+to_string(first_q)
   +" full_rows="+to_string(full.size())+" selected_rows="+to_string(count(used.begin(),used.end(),1))+" rank="+to_string(initial->rows.size())
   +" iterations="+to_string(iteration+1)+" seconds="+to_string(elapsed(started)));
  return result;
 }
}
