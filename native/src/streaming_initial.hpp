#pragma once
#include <variant>
struct StreamingBoundaryStats{uint64_t rows=0,entries=0,index_entries=0;double index_seconds=0,generate_seconds=0,reduce_seconds=0;};
inline thread_local StreamingBoundaryStats streaming_boundary_stats;
class BoundaryRowIndex {
 template<class Key>struct Source{Key key;Entry coefficient;};
 const vector<Gen>&gs;const Basis&domain;Field f;
 vector<uint64_t>offset;vector<uint32_t>lengths;
 variant<vector<Source<uint32_t>>,vector<Source<uint64_t>>>data;
public:
 BoundaryRowIndex(const vector<Gen>&generators,const Basis&a,const Basis&b,Field field):gs(generators),domain(a),f(field),offset(gs.size()+1),lengths(gs.size()){
  progress_phase("streaming boundary reverse index",domain.blocks.size());
  int workers=domain.blocks.size()>=16?internal_workers():1;
#ifdef HUR_PACKED31
  using StagedWord=uint32_t;
#else
  using StagedWord=uint64_t;
#endif
  struct RawItem{StagedWord word;Entry target_length,coefficient;};
  auto used=budget_bytes(),available=used>=memory_limit?0:memory_limit-used;
  uint64_t max_staged=available/(4*sizeof(RawItem));
  vector<vector<RawItem>>parts(workers);
  vector<uint8_t>wide_flags(workers);
  atomic<uint64_t>staged_count{0};
  atomic<bool>overflowed{max_staged==0};
  if(max_staged>0)parallel_for(workers,workers,[&](size_t tid){
   auto&local=parts[tid];bool local_wide=false;uint64_t local_added=0;
   for(size_t i=tid;i<domain.blocks.size();i+=workers){
    if((i&127)==tid)check_resources();
    auto block=domain.blocks[i];int bw=gs[block.gid].w;
    for(const auto&t:boundary_terms(gs,block.gid))if(t.residue&&b.offset[t.target]>=0){
     int length=bw-gs[t.target].w;
     if(length<=0||length>=32)throw runtime_error("streamed boundary requires positive word lengths below32");
     uint64_t key=word_offsets[length]+t.word;
     local_wide|=key>UINT32_MAX;
     if(!overflowed.load(memory_order_relaxed)){
      if(++local_added>=1024){
       if(staged_count.fetch_add(local_added,memory_order_relaxed)+local_added>max_staged){overflowed.store(true,memory_order_relaxed);vector<RawItem>().swap(local);}
       local_added=0;
      }
      if(!overflowed.load(memory_order_relaxed))local.push_back({StagedWord(t.word),{uint32_t(t.target),uint32_t(length)},{block.gid,uint32_t(t.residue)}});
     }
    }
   }
   if(local_added&&!overflowed.load(memory_order_relaxed)){
    if(staged_count.fetch_add(local_added,memory_order_relaxed)+local_added>max_staged){overflowed.store(true,memory_order_relaxed);vector<RawItem>().swap(local);}
   }
   wide_flags[tid]=local_wide;
  });
  bool wide=false;for(auto wf:wide_flags)wide|=wf!=0;
  bool use_staged=!overflowed.load(memory_order_relaxed);
  if(use_staged){
   for(const auto&local:parts)for(const auto&it:local){auto target=it.target_length.col;offset[target+1]++;lengths[target]|=uint32_t(1)<<it.target_length.value;}
  }else{
   for(auto&local:parts)vector<RawItem>().swap(local);
   size_t done=0;
   for(auto block:domain.blocks){if((done++&127)==0){check_resources();progress_count(done);}for(const auto&t:boundary_terms(gs,block.gid))if(t.residue&&b.offset[t.target]>=0){int length=gs[block.gid].w-gs[t.target].w;if(length<=0||length>=32)throw runtime_error("streamed boundary requires positive word lengths below32");offset[t.target+1]++;lengths[t.target]|=uint32_t(1)<<length;wide|=word_offsets[length]+t.word>UINT32_MAX;}}
  }
  for(size_t i=1;i<offset.size();i++)offset[i]+=offset[i-1];
  if(wide)data=vector<Source<uint64_t>>();
  visit([&](auto&sources){using Item=typename decay_t<decltype(sources)>::value_type;check_resources(offset.back()*sizeof(Item));sources.resize(offset.back());auto at=offset;
   if(use_staged){
    for(auto&local:parts){
     for(const auto&it:local){Item item;item.key=word_offsets[it.target_length.value]+it.word;item.coefficient=it.coefficient;sources[at[it.target_length.col]++]=item;}
     vector<RawItem>().swap(local);
    }
   }else{
    size_t done=0;
    for(auto block:domain.blocks){if((done++&127)==0)check_resources();for(const auto&t:boundary_terms(gs,block.gid))if(t.residue&&b.offset[t.target]>=0){int length=gs[block.gid].w-gs[t.target].w;Item item;item.key=word_offsets[length]+t.word;item.coefficient={block.gid,uint32_t(t.residue)};sources[at[t.target]++]=item;}}
   }
   int sort_workers=internal_workers();
   parallel_for(sort_workers,sort_workers,[&](size_t tid){for(size_t i=tid;i<b.blocks.size();i+=sort_workers){if((i&1023)==tid)check_resources();auto gid=b.blocks[i].gid;sort(sources.begin()+offset[gid],sources.begin()+offset[gid+1],[](auto a,auto b){return a.key!=b.key?a.key<b.key:a.coefficient.col<b.coefficient.col;});}});
  },data);
 }
 uint64_t size()const{return offset.back();}
 uint64_t target_size(uint32_t target)const{return offset[target+1]-offset[target];}
 vector<Entry>row(uint32_t target,uint64_t word,int word_length)const{
  vector<Entry>out;
  visit([&](const auto&sources){auto mask=lengths[target];auto first=sources.begin()+offset[target],last=sources.begin()+offset[target+1];auto&unshuffle=sector_unshuffle();
   while(mask){int length=__builtin_ctz(mask);mask&=mask-1;int left_length=word_length-length;if(left_length<=0)continue;
    const uint32_t*dense_idx=word_tables->dense[left_length]?word_tables->dense[left_length]->index.data():nullptr;
    for(auto term:*unshuffle.get(word,word_length,left_length)){auto key=word_offsets[length]+term.right;auto found=lower_bound(first,last,key,[](auto entry,uint64_t value){return entry.key<value;});if(found==last||found->key!=key)continue;auto local=dense_idx?dense_idx[term.left]:word_tables->index(left_length,term.left);auto coefficient=f.fromint(term.value);
     for(;found!=last&&found->key==key;found++)out.push_back({uint32_t(domain.offset[found->coefficient.col])+local,f.mul(found->coefficient.value,coefficient)});
    }
   }
  },data);
  sort(out.begin(),out.end(),[](auto a,auto b){return a.col<b.col;});size_t used=0;for(auto x:out){if(used&&out[used-1].col==x.col)out[used-1].value=f.add(out[used-1].value,x.value);else out[used++]=x;}size_t nonzero=0;for(size_t i=0;i<used;i++)if(out[i].value)out[nonzero++]=out[i];out.resize(nonzero);return out;
 }
};
inline shared_ptr<Echelon>stream_initial_space(const vector<Gen>&gs,const Basis&domain,const Basis&codomain,int w,Field f){
 auto result=make_shared<Echelon>(f,domain.size);result->ordering_initialized=true;streaming_boundary_stats={};auto started=Clock::now();
 size_t batch=8192;if(auto value=getenv("HUR_STREAM_BATCH"))batch=max<size_t>(128,strtoull(value,nullptr,10));int workers=internal_workers();InitialPartialCheckpoint checkpoint(gs,domain,codomain,w,f,batch);checkpoint.load(*result);if(checkpoint.complete)return result;
 BoundaryRowIndex index(gs,domain,codomain,f);streaming_boundary_stats.index_seconds=elapsed(started);streaming_boundary_stats.index_entries=index.size();
 auto blocks=codomain.blocks;stable_sort(blocks.begin(),blocks.end(),[&](auto a,auto b){if(a.r!=b.r)return a.r<b.r;auto x=index.target_size(a.gid),y=index.target_size(b.gid);return x!=y?x<y:a.gid<b.gid;});
 struct Query{uint32_t target,id;uint64_t word;int length;};vector<Query>queries;queries.reserve(batch);uint64_t visited=0;
 vector<unique_ptr<Delayed31Row<int32_t>>>work32;vector<unique_ptr<Delayed31Row<int64_t>>>work64;
 const bool use_delayed31=getenv("HUR_SPARSE_BITMAP")&&f.p==31&&(delayed31_enabled()||checkpoint.within);
 auto consume=[&](){if(queries.empty()||result->rows.size()==domain.size){queries.clear();return;}if(visited<checkpoint.outer){visited+=queries.size();queries.clear();if(visited>checkpoint.outer)throw runtime_error("partial initial outer cursor is not a row-batch boundary");return;}check_resources();auto generated=Clock::now();vector<vector<Entry>>rows(queries.size());progress_phase("streaming boundary row generation",codomain.size);
  parallel_for(workers,workers,[&](size_t tid){for(size_t i=tid;i<queries.size();i+=workers){if((i&1023)==tid)check_resources();auto q=queries[i];rows[i]=index.row(q.target,q.word,q.length);}});streaming_boundary_stats.generate_seconds+=elapsed(generated);
  vector<uint32_t>order;order.reserve(rows.size());for(uint32_t i=0;i<rows.size();i++){streaming_boundary_stats.entries+=rows[i].size();if(!rows[i].empty())order.push_back(i);}stable_sort(order.begin(),order.end(),[&](auto a,auto b){return rows[a].size()<rows[b].size();});vector<uint8_t>selected(rows.size());auto before=result->independent.size();vector<uint32_t>local_ids;local_ids.reserve(queries.size());for(auto&q:queries)local_ids.push_back(q.id);
  InitialPanelScope panel_scope(visited==checkpoint.outer?checkpoint.within:0,[&](Echelon&e,size_t done,bool force){checkpoint.save(e,visited,done,false,before,local_ids,force);});auto reduced=Clock::now();
  if(use_delayed31){
   try{if(delayed31_fits32(result->ncols))certify_initial_delayed31<int32_t>(*result,rows,order,selected,&work32);else certify_initial_delayed31<int64_t>(*result,rows,order,selected,&work64);}
   catch(...){auto failure=current_exception();if(initial_panel_hooks)try{initial_panel_progress(*result,initial_panel_hooks->committed,true);}catch(const exception&error){logline("PARTIAL_SAVE_FAILED "+string(error.what())+"; previous atomic snapshot retained",true);}rethrow_exception(failure);}
  }else certify_initial_space(*result,rows,order,selected);
  streaming_boundary_stats.reduce_seconds+=elapsed(reduced);
  for(size_t j=before;j<result->independent.size();j++)result->independent[j]=queries[result->independent[j]].id;visited+=queries.size();streaming_boundary_stats.rows=visited;progress_count(visited,result->rows.size(),result->nnz);queries.clear();
 };
 for(auto block:blocks){if(result->rows.size()==domain.size)break;for(uint32_t j=0;j<block.size;j++){queries.push_back({block.gid,block.offset+j,sector_word(block.r,block.s,j),block.r});if(queries.size()==batch){consume();if(result->rows.size()==domain.size)break;}}}consume();
 checkpoint.save(*result,visited,0,true,result->rows.size(),{},true);
 logline("STREAM_INITIAL rows="+to_string(visited)+" columns="+to_string(domain.size)+" entries="+to_string(streaming_boundary_stats.entries)+" reverse_entries="+to_string(index.size())+" rank="+to_string(result->rows.size())+" index_s="+to_string(streaming_boundary_stats.index_seconds)+" generate_s="+to_string(streaming_boundary_stats.generate_seconds)+" reduce_s="+to_string(streaming_boundary_stats.reduce_seconds)+" seconds="+to_string(elapsed(started)),true);
 return result;
}
