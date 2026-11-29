#pragma once
#include "strip.hpp"
#include "binary.hpp"
inline void write_gen(BinaryWriter&w,const Gen&g){w.var(g.p);w.var(g.w);w.var(g.s);w.var(g.d.size());for(auto&t:g.d){
#ifdef HUR_PACKED31
 if(t.target>=(1ull<<27)||t.word>UINT32_MAX||t.residue>31)throw runtime_error("packed term overflow");w.u64((uint64_t(t.word)<<32)|(uint64_t(t.target)<<5)|t.residue);
#else
 w.var(t.target);w.var(t.word);
#ifdef HUR_FP
 w.var(t.residue);
#else
 w.big(t.value);
#endif
#endif
}}
inline Gen read_gen(BinaryReader&r,bool packed_file){Gen g;g.p=r.var();g.w=r.var();g.s=r.var();auto n=r.var();check_resources(n*sizeof(Term));g.d.reserve(n);for(uint64_t i=0;i<n;i++){
 uint32_t target;uint64_t word;uint32_t value=0;
 if(packed_file){auto x=r.u64();target=(x>>5)&((1u<<27)-1);word=x>>32;value=x&31;}
 else{auto t=r.var();if(t>UINT32_MAX)throw runtime_error("checkpoint target index overflow");target=t;word=r.var();}
#ifdef HUR_FP
 if(!packed_file)value=r.var();
#ifdef HUR_PACKED31
 if(target>=(1u<<27)||word>UINT32_MAX||value>=31)throw runtime_error("checkpoint exceeds packed F31 format; use hurwitz-fp --prime 31");
#endif
 g.d.push_back({target,word,value});
#else
 if(packed_file)throw runtime_error("cannot use a modular checkpoint in rational mode");auto exact=r.big();g.d.push_back({target,word,move(exact),0});
#endif
 }return g;}
inline bool packed_build(){
#ifdef HUR_PACKED31
 return true;
#else
 return false;
#endif
}
inline string coefficient_tag(uint32_t prime){
#ifdef HUR_FP
 return "p"+to_string(prime);
#else
 (void)prime;return "Q";
#endif
}
inline void write_header(BinaryWriter&w,const string&kind,uint64_t config,uint64_t source,int n,int s,uint32_t prime){w.text("HURWITZ_SD_V1");w.text(kind);w.u64(config);w.u64(source);w.var(n);w.var(s);w.var(prime);w.var(packed_build());}
inline bool read_header(BinaryReader&r,const string&kind,uint64_t config,uint64_t source,int n,int s,uint32_t prime){if(r.text()!="HURWITZ_SD_V1"||r.text()!=kind||r.u64()!=config||r.u64()!=source||r.var()!=unsigned(n)||r.var()!=unsigned(s)||r.var()!=prime)throw runtime_error("checkpoint configuration or source mismatch");return r.var()!=0;}
struct State{vector<Gen>gs{{0,0,0,{}}};vector<vector<uint64_t>>history;int completed=0;bool window=false;uint64_t fingerprint=0;bool resident=true;};
inline void save_state(const filesystem::path&path,const State&state,uint64_t config,int cutoff,uint32_t prime){BinaryWriter w(path);write_header(w,"state",config,0,0,0,prime);w.var(cutoff);w.var(state.completed);w.var(state.window);w.u64(state.fingerprint);w.var(state.history.size());for(auto&row:state.history){w.var(row.size());for(auto x:row)w.var(x);}w.var(state.gs.size());auto progress=Clock::now();size_t done=0;for(auto&g:state.gs){write_gen(w,g);done++;if((done&255)==0)progress_count(done);if(elapsed(progress)>progress_interval){check_resources();logline("CHECKPOINT writing "+path.string()+" generators="+to_string(done)+"/"+to_string(state.gs.size()));progress=Clock::now();}}w.finish();}
inline State load_state(const filesystem::path&path,uint64_t config,int cutoff,uint32_t prime,bool maps=true){State state;state.fingerprint=config;if(!filesystem::exists(path))return state;BinaryReader r(path);bool packed=read_header(r,"state",config,0,0,0,prime);if(r.var()!=unsigned(cutoff))throw runtime_error("checkpoint cutoff mismatch");state.completed=r.var();state.window=r.var();state.fingerprint=r.u64();auto n=r.var();if(n!=unsigned(state.completed))throw runtime_error("invalid checkpoint history");state.history.resize(n);for(auto&row:state.history){auto columns=r.var();if(columns!=unsigned(cutoff+1))throw runtime_error("checkpoint history width mismatch");row.resize(columns);for(auto&x:row)x=r.var();}auto count=r.var();if(count>UINT32_MAX)throw runtime_error("too many checkpoint generators");state.gs.clear();if(maps){check_resources(count*sizeof(Gen));state.gs.reserve(count);for(uint64_t i=0;i<count;i++){auto g=read_gen(r,packed);for(auto&t:g.d)if(t.target>=i)throw runtime_error("checkpoint differential has invalid target");state.gs.push_back(move(g));}r.finish();}else r.finish(true);state.resident=maps;return state;}
inline void write_mod_result(BinaryWriter&w,const SectorResult&result){w.var(result.beta.size());for(auto b:result.beta)w.var(b);w.var(result.cycles.size());for(auto&c:result.cycles){w.var(c.p);w.var(c.w);w.var(c.s);w.var(c.free);w.var(c.v.size());for(auto x:c.v){w.var(x.col);w.var(x.value);}}}
inline SectorResult read_mod_result(BinaryReader&r,int cutoff){SectorResult result;auto columns=r.var();if(columns!=unsigned(cutoff+1))throw runtime_error("cached result width mismatch");result.beta.resize(columns);for(auto&x:result.beta)x=r.var();auto count=r.var();check_resources(count*sizeof(Candidate));result.cycles.resize(count);for(auto&c:result.cycles){c.p=r.var();c.w=r.var();c.s=r.var();c.free=r.var();auto n=r.var();check_resources(n*sizeof(Entry));c.v.reserve(n);for(uint64_t i=0;i<n;i++){auto col=r.var(),value=r.var();
#ifdef HUR_PACKED31
 if(col>=(1u<<27)||value>=31)throw runtime_error("cached entry exceeds packed F31 encoding");
#endif
 c.v.push_back({uint32_t(col),uint32_t(value)});}}return result;}
struct CompletedSector{vector<uint32_t>beta;vector<Gen>gens;};
inline void save_completed(const filesystem::path&path,const CompletedSector&result,uint64_t config,uint64_t source,int n,int s,uint32_t prime){BinaryWriter w(path);write_header(w,"sector",config,source,n,s,prime);w.var(result.beta.size());for(auto x:result.beta)w.var(x);w.var(result.gens.size());for(auto&g:result.gens)write_gen(w,g);w.finish();}
inline CompletedSector load_completed(const filesystem::path&path,uint64_t config,uint64_t source,int n,int s,uint32_t prime,int cutoff){BinaryReader r(path);auto packed=read_header(r,"sector",config,source,n,s,prime);CompletedSector result;auto columns=r.var();if(columns!=unsigned(cutoff+1))throw runtime_error("sector width mismatch");result.beta.resize(columns);for(auto&x:result.beta)x=r.var();auto count=r.var();check_resources(count*sizeof(Gen));result.gens.reserve(count);for(uint64_t i=0;i<count;i++)result.gens.push_back(read_gen(r,packed));r.finish();return result;}
