#include "equivariant/continuation.hpp"
#ifndef HUR_FP
#error The finite-field driver requires HUR_FP
#endif
using namespace equivariant;

namespace field_driver {
uint64_t phi(uint64_t n){auto result=n;for(uint64_t p=2;p*p<=n;p++)if(n%p==0){result=result/p*(p-1);while(n%p==0)n/=p;}if(n>1)result=result/n*(n-1);return result;}
string unavailable(const Options&o,const vector<Component>&components){
 if(!o.sector_symmetry)return "sector symmetry was explicitly disabled";
 if(group_family==GroupFamily::catalog)return {};
 for(auto&c:components){uint64_t size=1;if(group_family==GroupFamily::dihedral)size=c.blocks[0]*phi(c.blocks[0]);else for(auto n:c.blocks)if(n>2){size*=n*phi(n);if(size>2048)break;}
  if(size>2048)return "symmetry group exceeds the supported action-table size";
  if(size%o.prime==0)return "coefficient prime divides a symmetry-group order";
 }return {};
}
uint64_t source(const Engine&e){return hash_number(hash_number(e.state.chain.fingerprint,e.state.chain.gs.size()),e.state.modules.size());}
filesystem::path final_path(const Component&c,const Engine&e,int n){return c.path.parent_path()/("equivariant_final_n"+to_string(n)+"_src"+to_string(source(e))+".scalar");}
void write_vector(const filesystem::path&path,const string&kind,uint64_t config,uint64_t src,int n,int sector,uint32_t prime,const vector<uint64_t>&beta){BinaryWriter w(path);write_header(w,kind,config,src,n,sector,prime);w.var(beta.size());for(auto x:beta)w.var(x);w.finish();}
vector<uint64_t>read_vector(const filesystem::path&path,const string&kind,uint64_t config,uint64_t src,int n,int sector,uint32_t prime,int k){BinaryReader r(path);read_header(r,kind,config,src,n,sector,prime);if(r.var()!=unsigned(k+1))throw runtime_error("finite-field count checkpoint width mismatch");vector<uint64_t>out(k+1);for(auto&x:out)x=r.var();r.finish();return out;}

// Exact counts in every requested degree. No zero-test rank target, discarded
// degree, or probabilistic bound enters this path. Maps are omitted only at
// the explicitly requested final weight, with the source prefix retained.
vector<uint64_t>final_counts(Engine&e,const Component&c,int n){
 if(e.state.chain.completed!=n-1)throw runtime_error("final counts require a complete preceding prefix");
 strip_window_state=e.state.chain.window;auto orbits=e.automorphisms.orbits(n);auto src=source(e);vector<vector<uint64_t>>values(orbits.size());auto work=e.work_directory/("final_counts_n"+to_string(n));
 auto used=budget_bytes(),available=used>=memory_limit?0:memory_limit-used;vector<uint64_t>costs;int q=max(1,n-e.options.k)-1;
 for(auto&orbit:orbits){Basis b(e.state.chain.gs,q,n,orbit.representative);costs.push_back(max<uint64_t>(64ull<<20,uint64_t(b.size)*2048));}sort(costs.begin(),costs.end(),greater<uint64_t>());int workers=0;uint64_t reserved=0;
 const size_t limit=min<size_t>(e.options.sector_worker_budget(),costs.size());
 for(size_t i=0;i<limit;i++){
  if(costs[i]>available-reserved)break;
  reserved+=costs[i];
  workers++;
 }
 workers=max(1,workers);
 ProgressHub hub("equivariant final counts",n,e.options.n,workers,Clock::now());hub.set_total(orbits.size());
 parallel_for(orbits.size(),workers,[&](size_t i){auto s=orbits[i].representative;SectorActivity activity(hub,s);auto path=work/("sector_"+to_string(s)+".counts");
  if(filesystem::exists(path)){values[i]=read_vector(path,"equivariant_final_sector_v1",c.config,src,n,s,e.field.p,e.options.k);hub.sector_saved(s,true);return;}
  VirtualBoundaryScope virtual_maps(e.state,e.automorphisms,e.field);PartialSectorScope partial(work/("partial_sector_"+to_string(s)),c.config,src,n,s);
  auto result=compute_sector(e.state.chain.gs,n,s,e.options.k,e.field,true);values[i].assign(result.beta.begin(),result.beta.end());write_vector(path,"equivariant_final_sector_v1",c.config,src,n,s,e.field.p,values[i]);hub.sector_saved(s);
 });
 vector<uint64_t>beta(e.options.k+1);for(size_t i=0;i<orbits.size();i++)for(int k=0;k<=e.options.k;k++){auto copies=orbits[i].sectors.size();if(values[i][k]>UINT64_MAX/copies||UINT64_MAX-beta[k]<values[i][k]*copies)throw runtime_error("finite-field dimension exceeds 64-bit component storage");beta[k]+=values[i][k]*copies;}return beta;
}
void mirror(Component&c,const Engine&e){c.state.completed=e.state.chain.completed;c.state.history=e.state.chain.history;c.state.fingerprint=e.state.chain.fingerprint;}
}

int main(int argc,char**argv){try{
 string backend="auto";vector<char*>arguments{argv[0]};
 for(int i=1;i<argc;i++){string key=argv[i];if(key=="--backend"){if(i+1==argc)throw runtime_error("missing --backend");backend=argv[++i];}else if(key=="--verify-symmetry")verify_symmetry=true;else{if(key=="--help"||key=="-h")cout<<"Exact finite-field tables.\n  --backend auto|fast|legacy  auto uses fast continuation for new runs; compatible legacy resume\n  --verify-symmetry         check fast cycle maps and equivariance\n";arguments.push_back(argv[i]);}}
 if(backend!="auto"&&backend!="fast"&&backend!="legacy")throw runtime_error("--backend requires auto, fast, or legacy");
 auto options=parse_options(arguments.size(),arguments.data());if(options.self_test){self_test();return 0;}
 // Inspect the existing native format before selecting a basis. Its maps
 // cannot be relabeled as equivariant maps without rebuilding the prefix.
 auto legacy=components_for(options);bool old_state=false;for(auto&c:legacy)old_state|=filesystem::exists(c.path)||c.counts_only;
 auto reason=field_driver::unavailable(options,legacy);
 if(backend=="legacy"||(backend=="auto"&&(old_state||!reason.empty()))){if(verify_symmetry)throw runtime_error("--verify-symmetry requires a supported fast run; choose a fresh checkpoint directory");logline("BACKEND legacy reason="+(backend=="legacy"?string("explicit choice"):old_state?string("existing state.bin checkpoint"):reason),true);vector<Component>().swap(legacy);return released_solver_main(arguments.size(),arguments.data());}
 if(!reason.empty())throw runtime_error("fast backend unavailable: "+reason+"; use --backend legacy");
 vector<Component>().swap(legacy);configure_continuation(options.prime);open_diagnostic_log(options.log_file);signal(SIGINT,[](int){interrupted=1;});signal(SIGTERM,[](int){interrupted=1;});unsetenv("HUR_COLUMN_ORDER");unsetenv("HUR_HENSEL");unsetenv("HUR_REORDER");
 RunLock lock(options.directory/"run.lock");auto components=equivariant_components(options);vector<unique_ptr<Engine>>engines;int common=components.empty()?0:options.n;
 for(auto&c:components){partition_blocks=c.blocks;init_words(min(options.k+2,options.n));auto e=make_unique<Engine>(options);e->load(c.path,c.config);e->work_directory=c.path.parent_path()/"orbit_work";e->work_config=c.config;field_driver::mirror(c,*e);
  if(options.final_counts&&e->state.chain.completed+1==options.n){auto path=field_driver::final_path(c,*e,options.n);if(filesystem::exists(path)){auto beta=field_driver::read_vector(path,"equivariant_final_counts_v1",c.config,field_driver::source(*e),options.n,0,options.prime,options.k);c.state.history.push_back(move(beta));c.state.completed=options.n;c.counts_only=true;}}
  common=min(common,c.state.completed);engines.push_back(move(e));
 }
 string name=instance_name(options.d);auto output=options.directory/("results_"+name+"_k"+to_string(options.k)+"_"+coefficient_tag(options.prime)+"_"+options.space);auto rows=collect_rows(components,options,common);write_report(rows,options,output);write_multigrade(components,options,output,common);update_combined(rows,options,output);
 int zeros=0;bool positive=false;for(auto&row:rows){auto&v=options.space=="whole"?row.whole:row.full;if(v[options.stop_degree]){positive=true;zeros=0;}else if(positive)zeros++;}
 ostringstream memory;memory<<fixed<<setprecision(1)<<memory_limit/1073741824.;logline("RUN backend=fast group="+name+" k="+to_string(options.k)+" target_n="+to_string(options.n)+" mode="+coefficient_tag(options.prime)+" components="+to_string(components.size())+" completed_through="+to_string(common)+" max_threads="+to_string(worker_threads)+" compute_budget="+to_string(thread_budget())+" sector_limit="+to_string(options.sector_worker_budget())+" internal_limit="+to_string(internal_workers())+" memory_budget_GiB="+memory.str()+" checkpoint_dir="+options.directory.string(),true);
 for(int n=common+1;n<=options.n;n++){
  if(options.zero_tail&&zeros>=options.zero_tail){logline("STOP verified zero stretch; this is not an all-n stability certificate");break;}
  auto started=Clock::now();logline("N_BEGIN n="+to_string(n)+"/"+to_string(options.n)+" completed_weights="+to_string(n-1)+"/"+to_string(options.n));
  for(size_t i=0;i<components.size();i++){auto&c=components[i];auto&e=*engines[i];if(c.state.completed>=n)continue;partition_blocks=c.blocks;init_words(min(options.k+2,options.n));
   if(options.final_counts&&n==options.n){auto beta=field_driver::final_counts(e,c,n);field_driver::write_vector(field_driver::final_path(c,e,n),"equivariant_final_counts_v1",c.config,field_driver::source(e),n,0,options.prime,beta);c.state.history.push_back(move(beta));c.state.completed=n;c.counts_only=true;}
   else{e.advance(n);e.save(c.path,c.config);
    if(!options.multigrade.empty()&&main_blocks(c.blocks,options.d)){auto degrees=sector_multidegrees(c.blocks,n);map<vector<int>,vector<uint64_t>>graded;for(auto [s,j,dim]:e.contributions){auto&row=graded[degrees.at(s)];row.resize(options.k+1);if(j<=unsigned(options.k))row[j]+=dim;}for(auto s:weight_sectors(n)){auto&row=graded[degrees.at(s)];row.resize(options.k+1);}save_multigrade(c,n,graded);}if(!options.keep_sectors)filesystem::remove_all(e.work_directory/("n"+to_string(n)));field_driver::mirror(c,e);}
  }
  rows=collect_rows(components,options,n);write_report(rows,options,output);write_multigrade(components,options,output,n);append_report(rows.back(),options,output);auto&row=rows.back();string message="RESULT n="+to_string(n)+"/"+to_string(options.n)+" weight_elapsed="+seconds_text(elapsed(started))+" field="+coefficient_tag(options.prime);if(options.space!="full")message+=" whole="+sequence_string(row.whole);if(options.space!="whole")message+=" full="+sequence_string(row.full);logline(message);update_combined(rows,options,output,true);
  auto&v=options.space=="whole"?row.whole:row.full;if(v[options.stop_degree]){positive=true;zeros=0;}else if(positive)zeros++;
 }
 logline("SAVED "+(output/"betti.csv").string()+" and sequences.txt");logline("Positive counts are finite-field upper bounds for rational Betti numbers; zero counts certify rational vanishing.");hur_profile::print("total");return 0;
}catch(const bad_alloc&){cerr<<"ERROR allocation failed; committed checkpoints retained\n";return 2;}catch(const exception&e){cerr<<"ERROR "<<e.what()<<'\n';return interrupted?130:1;}}
