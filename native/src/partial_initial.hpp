#pragma once
#include "binary.hpp"
// Separate, explicitly versioned scratch snapshots. The established source
// and completed-sector checkpoint formats are unchanged.
inline double sector_checkpoint_seconds=300;
struct PartialSectorContext {filesystem::path directory;uint64_t config=0,source=0;int n=0,sector=0;};
inline thread_local PartialSectorContext partial_sector_context;
struct PartialSectorScope {
 PartialSectorContext previous;
 PartialSectorScope(filesystem::path directory,uint64_t config,uint64_t source,int n,int sector):previous(partial_sector_context){partial_sector_context={move(directory),config,source,n,sector};}
 ~PartialSectorScope(){partial_sector_context=move(previous);}
};
struct InitialPanelHooks {size_t resume=0,committed=0;function<void(Echelon&,size_t,bool)>save;};
inline thread_local InitialPanelHooks*initial_panel_hooks=nullptr;
inline void initial_panel_progress(Echelon&e,size_t done,bool force=false){if(initial_panel_hooks){initial_panel_hooks->committed=done;initial_panel_hooks->save(e,done,force);}}
struct InitialPanelScope {
 InitialPanelHooks hooks;InitialPanelHooks*previous;
 InitialPanelScope(size_t resume,function<void(Echelon&,size_t,bool)>save):hooks{resume,resume,move(save)},previous(initial_panel_hooks){initial_panel_hooks=&hooks;}
 ~InitialPanelScope(){initial_panel_hooks=previous;}
};
class InitialPartialCheckpoint {
 static constexpr const char* format="HUR_INITIAL_PANELS_V2";
 filesystem::path path;uint64_t key=0;Clock::time_point last=Clock::now();bool active=false;
 uint64_t minimum_entries=1ull<<20;
 static uint64_t entries(const Echelon&e){uint64_t out=0;for(auto&r:e.rows)out+=r.size();return out;}
public:
 uint64_t outer=0,within=0;bool complete=false,loaded=false;
 InitialPartialCheckpoint(const vector<Gen>&gs,const Basis&domain,const Basis&codomain,int weight,Field f,size_t batch){
  auto&c=partial_sector_context;active=sector_checkpoint_seconds>0&&!c.directory.empty();
  if(!active)return;if(auto v=getenv("HUR_PARTIAL_MIN_ENTRIES"))minimum_entries=strtoull(v,nullptr,10);
  path=c.directory/("initial_q"+to_string(domain.blocks.empty()?-1:domain.blocks.front().gid)+"_cols"+to_string(domain.size)+".panels");
  key=hash_string(c.config,f.p==31?format:"HUR_INITIAL_PANELS_V3");for(uint64_t x:{c.source,uint64_t(c.n),uint64_t(c.sector),uint64_t(weight),uint64_t(f.p),uint64_t(domain.size),uint64_t(codomain.size),uint64_t(batch),uint64_t(getenv("HUR_STREAM_TRIANGULAR")!=nullptr)})key=hash_number(key,x);
  auto hash_block=[&](const Block& block){
   key=hash_number(key,block.gid);
   key=hash_number(key,block.offset);
   key=hash_number(key,block.size);
   key=hash_number(key,block.r);
   key=hash_number(key,block.s);
  };
  // Distinct continuation bases can have identical weights and dimensions.
  // Bind saved pivots to the maps used to generate the streaming rows.
  for(const auto& block:domain.blocks){
   check_resources();
   hash_block(block);
   const auto& terms=boundary_terms(gs,block.gid);
   key=hash_number(key,terms.size());
   for(const auto& term:terms){
    key=hash_number(key,term.target);
    key=hash_number(key,term.word);
    key=hash_number(key,term.residue);
   }
  }
  for(const auto& block:codomain.blocks)hash_block(block);
 }
 void load(Echelon&e){
  if(!active||!filesystem::exists(path))return;auto started=Clock::now();BinaryReader r(path);
  const auto saved_format=r.text();
  if(saved_format=="HUR_INITIAL_PANELS_V1"){
   logline("PARTIAL_REBUILD saved pivots predate differential fingerprints path="+path.string(),true);
   return;
  }
  if(saved_format!=(e.f.p==31?format:"HUR_INITIAL_PANELS_V3"))throw runtime_error("unsupported partial initial checkpoint format: "+path.string());
  if(r.u64()!=key){
   logline("PARTIAL_REBUILD saved pivots belong to a different boundary path="+path.string(),true);
   return;
  }
  if(r.var()!=e.ncols||r.var()!=e.f.p)throw runtime_error("invalid partial initial checkpoint dimensions or field: "+path.string());
  outer=r.var();within=r.var();complete=r.var()!=0;auto rank=r.var();if(rank>e.ncols)throw runtime_error("partial checkpoint rank exceeds columns");check_resources(rank*(sizeof(vector<Entry>)*2+sizeof(uint32_t)*2));e.rows.reserve(rank);e.independent.reserve(rank);e.lower_inverse.reserve(rank);e.nnz=0;bool narrow=e.ncols<(1u<<27);vector<char>buffer(1<<20);
  for(uint64_t i=0;i<rank;i++){
   if((i&127)==0)check_resources();auto id=r.var(),inverse=r.var(),count=r.var();if(id>UINT32_MAX||!inverse||inverse>=e.f.p||!count||count>e.ncols)throw runtime_error("invalid partial initial row metadata");check_resources(count*sizeof(Entry));vector<Entry>row;row.reserve(count);uint32_t previous=0;
   if(e.f.p==31){
    for(uint64_t at=0;at<count;){auto take=min<uint64_t>(count-at,buffer.size()/(narrow?4:8)),bytes=take*(narrow?4:8);r.bytes(buffer.data(),bytes);
     for(uint64_t j=0;j<take;j++){uint64_t x=0;for(int k=(narrow?4:8)-1;k>=0;k--)x=(x<<8)|uint8_t(buffer[j*(narrow?4:8)+k]);uint64_t col=x>>5;auto value=uint32_t(x&31);if(col>=e.ncols||!value||value>=31||(at+j&&col<=previous))throw runtime_error("invalid partial initial coefficient");row.push_back({uint32_t(col),value});previous=col;}
     at+=take;
    }
   }else{
    for(uint64_t j=0;j<count;j++){
     auto col=r.var(),value=r.var();
     if(col>=e.ncols||!value||value>=e.f.p||(j&&col<=previous))throw runtime_error("invalid generic partial initial coefficient");
     row.push_back({uint32_t(col),uint32_t(value)});previous=col;
    }
   }
   auto leading=uint32_t(row.front().col);if(row.front().value!=1||e.pivot[leading]>=0)throw runtime_error("invalid partial initial pivot");e.pivot[leading]=e.rows.size();e.nnz+=row.size();e.rows.push_back(move(row));e.independent.push_back(id);e.lower.emplace_back();e.lower_inverse.push_back(inverse);
  }
  r.finish();e.ordering_initialized=true;check_pivot_limit(e.nnz);loaded=true;
  logline("PARTIAL_RESUMED phase=initial boundary outer_rows="+to_string(outer)+" panel_rows="+to_string(within)+" rank="+to_string(e.rows.size())+" pivot_entries="+to_string(e.nnz)+" complete="+to_string(complete)+" seconds="+to_string(elapsed(started))+" path="+path.string(),true);
 }
 void save(const Echelon&e,uint64_t query_start,uint64_t done,bool finished,size_t local_begin,const vector<uint32_t>&local_ids,bool force=false){
  if(!active||(!force&&elapsed(last)<sector_checkpoint_seconds))return;auto nnz=entries(e);if(nnz<minimum_entries)return;
  if(e.independent.size()!=e.rows.size()||e.lower_inverse.size()!=e.rows.size())throw runtime_error("cannot snapshot incomplete initial pivot metadata");
  filesystem::create_directories(path.parent_path());auto unit=e.ncols<(1u<<27)?4u:8u;auto need=nnz*(e.f.p==31?unit:20u)+uint64_t(e.rows.size())*32+(2ull<<20);auto space=filesystem::space(path.parent_path());if(space.available<need)throw runtime_error("insufficient free disk for atomic partial checkpoint; previous snapshot retained");
  auto started=Clock::now();logline("PARTIAL_SAVING phase=initial boundary rank="+to_string(e.rows.size())+" pivot_entries="+to_string(nnz)+" estimated_bytes="+to_string(need),true);
  BinaryWriter w(path);w.text(e.f.p==31?format:"HUR_INITIAL_PANELS_V3");w.u64(key);w.var(e.ncols);w.var(e.f.p);w.var(query_start);w.var(done);w.var(finished);w.var(e.rows.size());vector<char>buffer(1<<20);
  for(size_t i=0;i<e.rows.size();i++){
   auto id=e.independent[i];if(i>=local_begin){if(id>=local_ids.size())throw runtime_error("partial checkpoint local row id out of range");id=local_ids[id];}w.var(id);w.var(e.lower_inverse[i]);auto&row=e.rows[i];w.var(row.size());
   if(e.f.p==31){
    for(size_t at=0;at<row.size();){auto take=min<size_t>(row.size()-at,buffer.size()/unit);for(size_t j=0;j<take;j++){auto x=(uint64_t(row[at+j].col)<<5)|uint64_t(row[at+j].value);for(uint32_t k=0;k<unit;k++){buffer[j*unit+k]=char(x&255);x>>=8;}}w.bytes(buffer.data(),take*unit);at+=take;}
   }else for(auto entry:row){w.var(entry.col);w.var(entry.value);}
  }
  w.finish();last=Clock::now();logline("PARTIAL_SAVED phase=initial boundary outer_rows="+to_string(query_start)+" panel_rows="+to_string(done)+" complete="+to_string(finished)+" bytes="+to_string(filesystem::file_size(path))+" seconds="+to_string(elapsed(started))+" path="+path.string(),true);
 }
};
