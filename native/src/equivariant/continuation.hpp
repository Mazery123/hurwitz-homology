#define HUR_EQUIVARIANT_CONTINUATION
#define main released_solver_main
#include "../main.cpp"
#undef main
#include "action.hpp"
#include "orbit_cache.hpp"
#include "projectors.hpp"
#include "sparsify.hpp"
#include "translation_chains.hpp"
#include "product_chains.hpp"
#include "reflection_chains.hpp"
#ifdef __GLIBC__
#include <malloc.h>
#endif

namespace equivariant {
struct Metrics {double solve=0,quotient=0,representations=0,average=0,transport=0;uint64_t solved_sectors=0,all_sectors=0,terms=0,projected=0,averaged=0;};
inline bool verify_symmetry=false,internal_symmetry=false,cyclic_symmetry=false,affine_symmetry=false,reynolds_only=true,reference_symmetry=false,sparse_lifts=false;

// Shared by exact finite-field tables and certified-zero searches. The
// specialized cyclic/reflection quotients were validated for F31; other
// primes use the same equivariant builder without those extra reductions.
inline void configure_continuation(uint32_t prime){
 affine_symmetry=true;
 for(auto key:{"HUR_PRODUCT_CHAINS","HUR_TRANSLATION_CHAINS","HUR_D5_EIGEN_CHAINS"}){if(prime==31)setenv(key,"1",0);else unsetenv(key);}
 for(auto key:{"HUR_DIRECT_QUOTIENT","HUR_SPARSE_BITMAP","HUR_STREAM_INITIAL"})setenv(key,"1",0);
}

inline int matrix_inner_workers(){return getenv("HUR_SPARSE_BITMAP")?internal_workers():1;}
template<class Function>void matrix_cycle_for(size_t count,Function fn){parallel_for(count,matrix_inner_workers(),fn);}

vector<Gen>decode_cycles(const vector<Gen>&gs,const vector<Candidate>&cycles,Field f){
 vector<Gen>out;if(cycles.empty())return out;Basis basis(gs,cycles[0].p-1,cycles[0].w,cycles[0].s);
 for(auto&c:cycles){Gen g{c.p,c.w,c.s,{}};g.d.reserve(c.v.size());for(auto x:c.v){auto [target,word]=basis.decode(x.col);g.d.push_back({target,word,x.value});}normalize(g,f);out.push_back(move(g));}return out;
}
// Every modular differential is verified against the actual source maps.
void check_cycle(const Gen&cycle,const vector<Gen>&gs,Field f){
 unordered_map<WideKey,uint32_t,WideHash>residual;Shuffle&shuffle=sector_shuffle();uint64_t processed=0;
 for(auto t:cycle.d){auto&g=gs[t.target];for(auto u:boundary_terms(gs,t.target)){if((++processed&16383)==0)check_resources();auto coefficient=f.mul(t.residue,u.residue);for(auto product:*shuffle.get(t.word,cycle.w-g.w,u.word,g.w-gs[u.target].w)){WideKey key{product.word,u.target};auto&value=residual[key];value=f.add(value,f.mul(coefficient,f.fromint(product.value)));}}}
 for(auto&kv:residual)if(kv.second)throw runtime_error("equivariant differential has nonzero square");
}
vector<uint32_t>subgroup_generators(const Automorphisms&a,const vector<uint32_t>&elements){
 vector<uint32_t>generators;vector<uint8_t>seen(a.size);seen[0]=1;
 for(auto candidate:elements)if(!seen[candidate]){generators.push_back(candidate);vector<uint32_t>queue{0};fill(seen.begin(),seen.end(),0);seen[0]=1;for(size_t i=0;i<queue.size();i++)for(auto g:generators){auto h=a.mul(g,queue[i]);if(!seen[h]){seen[h]=1;queue.push_back(h);}}}return generators;
}
vector<vector<uint32_t>>averaging_chain(const Automorphisms&a,const vector<uint32_t>&elements,const vector<uint32_t>&initial=vector<uint32_t>{0}){
 vector<vector<uint32_t>>steps;vector<uint32_t>active=subgroup_generators(a,initial),previous=initial;
 for(auto generator:subgroup_generators(a,elements)){
  if(find(previous.begin(),previous.end(),generator)!=previous.end())continue;
  active.push_back(generator);vector<uint8_t>seen(a.size);seen[0]=1;vector<uint32_t>current{0};
  for(size_t i=0;i<current.size();i++)for(auto g:active){auto h=a.mul(g,current[i]);if(!seen[h]){seen[h]=1;current.push_back(h);}}
  sort(current.begin(),current.end());fill(seen.begin(),seen.end(),0);vector<uint32_t>transversal;
  for(auto t:current)if(!seen[t]){transversal.push_back(t);for(auto h:previous)seen[a.mul(t,h)]=1;}
  if(transversal.size()*previous.size()!=current.size())throw runtime_error("invalid averaging subgroup chain");
  steps.push_back(move(transversal));previous=move(current);
 }
 if(previous.size()!=elements.size())throw runtime_error("averaging chain did not generate stabilizer");
 return steps;
}
struct TraceScope {vector<SymStage>stages;bool old;vector<SymStage>*previous;TraceScope(bool needed=true):old(symmetry_quotient_needed),previous(symmetry_trace){symmetry_trace=&stages;symmetry_quotient_needed=needed;}~TraceScope(){symmetry_trace=previous;symmetry_quotient_needed=old;}};

struct Engine {
 // (sector, homological degree, dimension) of the modules found at the last weight.
 vector<array<uint32_t,3>>contributions;
 const Options&options;Field field;Automorphisms automorphisms;EquivariantState state;Metrics last;
 filesystem::path work_directory;uint64_t work_config=0;
 Engine(const Options&o):options(o),field{o.prime},automorphisms(internal_symmetry,cyclic_symmetry,affine_symmetry,o.prime){
#ifdef HUR_PACKED31
  if(pw[min<int>(o.k+1,pw.size()-1)]>(uint64_t(1)<<32))throw runtime_error("word length exceeds packed F31 format; use hurwitz-zero-wide");
#endif
  if(automorphisms.size%field.p==0)throw runtime_error("equivariant prototype needs a prime not dividing the symmetry-group order");
 }
 vector<OrbitModule>representative(const Automorphisms::ProductOrbit&product_orbit,int n,Metrics&metrics){
  int s=product_orbit.representative;TraceScope trace(product_orbit.stabilizer.size()>1);VirtualBoundaryScope virtual_maps(state,automorphisms,field);
  auto work_source=hash_number(hash_number(state.chain.fingerprint,state.chain.gs.size()),state.modules.size());
  PartialSectorScope partial(work_directory.empty()?filesystem::path{}:work_directory/("n"+to_string(n))/("partial_sector_"+to_string(s)),work_config,work_source,n,s);
  auto started=Clock::now();SectorResult result;uint32_t product_generator=0;int product_order=1;bool product_reduced=false;
  uint32_t reflection_generator=0;
  if(getenv("HUR_D5_EIGEN_CHAINS")&&n%2&&reflection_chain_generator(automorphisms,s,reflection_generator))result=reflection_chains(state,automorphisms,n,s,options.k,field,reflection_generator,reference_symmetry);
  else if(getenv("HUR_PRODUCT_CHAINS")&&product_chain_symmetry(automorphisms,s,field,product_generator,product_order)){product_reduced=true;result=product_chains(state,automorphisms,n,s,options.k,field,product_generator,product_order,reference_symmetry||product_orbit.stabilizer.size()!=size_t(product_order));}
  else if(getenv("HUR_TRANSLATION_CHAINS")&&group_family==GroupFamily::dihedral&&group->degree==5&&automorphisms.size==20&&n%2==0)result=translation_chains(state,automorphisms,n,s,options.k,field,reference_symmetry);
  else result=compute_sector(state.chain.gs,n,s,options.k,field,false);metrics.solve+=elapsed(started);
  vector<uint32_t>already_invariant{0};if(product_reduced&&!reference_symmetry){auto h=product_generator;while(h){already_invariant.push_back(h);h=automorphisms.mul(product_generator,h);}sort(already_invariant.begin(),already_invariant.end());}
  map<int,vector<Candidate>>by_degree;for(auto&cycle:result.cycles)by_degree[cycle.p].push_back(move(cycle));
  map<int,vector<Gen>>direct_lifts;for(auto&cycle:result.qgens)direct_lifts[cycle.p].push_back(move(cycle));
  vector<OrbitModule>modules;
  for(auto&stage:trace.stages){
   auto&candidates=by_degree[stage.p];auto direct=direct_lifts.find(stage.p);auto lifts=direct==direct_lifts.end()?decode_cycles(state.chain.gs,candidates,field):move(direct->second);
   auto exact_oracle=reference_symmetry?shared_ptr<ChainOracle>{}:stage.oracle;vector<uint8_t>protected_lifts(lifts.size());if(exact_oracle)for(uint32_t i=0;i<lifts.size();i++)protected_lifts[i]=exact_oracle->protected_summand(i);
   auto section_group=exact_oracle?exact_oracle->section_group():vector<uint32_t>{0};if(already_invariant.size()>section_group.size())section_group=already_invariant;
   OrbitModule module;module.p=stage.p;module.w=n;module.representative=s;module.dimension=lifts.size();module.sectors=product_orbit.sectors;module.section=product_orbit.section;module.stabilizer=product_orbit.stabilizer;
   module.stabilizer_index.assign(automorphisms.size,-1);module.ids.resize(module.sectors.size());
   for(uint32_t h=0;h<module.stabilizer.size();h++)module.stabilizer_index[module.stabilizer[h]]=h;
   check_resources(uint64_t(module.stabilizer.size())*module.dimension*sizeof(vector<Entry>));
   module.matrices.resize(module.stabilizer.size(),vector<vector<Entry>>(module.dimension));
   for(uint32_t i=0;i<module.dimension;i++)module.matrices[0][i]={{i,1}};
   for(auto h:already_invariant){auto hi=module.stabilizer_index[h];if(hi<0)throw runtime_error("product symmetry left the sector stabilizer");if(hi)for(uint32_t i=0;i<module.dimension;i++)module.matrices[hi][i]={{i,1}};}
   if(exact_oracle&&exact_oracle->section_group().size()==module.stabilizer.size()&&!reference_symmetry){
    for(auto h:module.stabilizer){auto hi=module.stabilizer_index[h];for(uint32_t i=0;i<module.dimension;i++)if(!exact_oracle->exact_action(h,i,module.matrices[hi][i]))throw runtime_error("equivariant reduced section lacks a stabilizer action");}
    if(verify_symmetry){for(auto&cycle:lifts)check_cycle(cycle,state.chain.gs,field);for(auto h:subgroup_generators(automorphisms,module.stabilizer)){auto hi=module.stabilizer_index[h];for(uint32_t i=0;i<module.dimension;i++)if(!same(transform(lifts[i],h,state,automorphisms,field),combination(lifts,module.matrices[hi][i],field)))throw runtime_error("reduced equivariant lift failed a generator action");}}
    vector<Candidate>().swap(candidates);stage.oracle.reset();module.lifts=move(lifts);modules.push_back(move(module));continue;
   }
   if(already_invariant.size()==module.stabilizer.size()&&product_reduced&&!reference_symmetry){
    if(verify_symmetry)for(auto&cycle:lifts){check_cycle(cycle,state.chain.gs,field);if(!same(transform(cycle,product_generator,state,automorphisms,field),cycle))throw runtime_error("product-chain lift is not invariant");}
    vector<Candidate>().swap(candidates);stage.oracle.reset();module.lifts=move(lifts);modules.push_back(move(module));continue;
   }
   if(module.stabilizer.size()==1){module.lifts=move(lifts);modules.push_back(move(module));continue;}
   auto t=Clock::now();progress_phase("symmetry homology projection");HomologyProjector projection(state.chain.gs,stage,candidates,field);metrics.quotient+=elapsed(t);
   vector<vector<Entry>>().swap(stage.matrix);vector<Candidate>().swap(candidates);
   matrix_cycle_for(lifts.size(),[&](size_t i){if(protected_lifts[i]&&!verify_symmetry)return;auto coordinate=projection.coordinates_image(lifts[i],0,i);if(coordinate.size()!=1||coordinate[0].col!=i||coordinate[0].value!=1)throw runtime_error("homology lift is not normalized for symmetry projection");});
   t=Clock::now();auto generators=subgroup_generators(automorphisms,module.stabilizer);
   auto required=reference_symmetry?vector<uint32_t>(module.stabilizer.begin()+1,module.stabilizer.end()):generators;
   if(!reference_symmetry)required.erase(remove_if(required.begin(),required.end(),[&](auto h){return binary_search(already_invariant.begin(),already_invariant.end(),h);}),required.end());
   progress_phase("stabilizer generator actions",required.size());
   const uint64_t cache_limit=64ull<<20;uint64_t cache_bytes=0;bool cache_enabled=reference_symmetry;vector<vector<Gen>>cached(module.stabilizer.size());if(cache_enabled)cached[0]=lifts;
   size_t completed_actions=0;
   for(auto h:required){
    auto hi=module.stabilizer_index[h];vector<Gen>transformed;if(cache_enabled)transformed.reserve(lifts.size());
    if(!cache_enabled)matrix_cycle_for(lifts.size(),[&](size_t i){if(exact_oracle&&exact_oracle->exact_action(h,i,module.matrices[hi][i]))return;auto cycle=transform(lifts[i],h,state,automorphisms,field);module.matrices[hi][i]=projection.coordinates_image(cycle,h,i);});
    else for(uint32_t i=0;i<lifts.size();i++){auto cycle=transform(lifts[i],h,state,automorphisms,field);module.matrices[hi][i]=projection.coordinates(cycle);cache_bytes+=cycle.d.size()*sizeof(Term);transformed.push_back(move(cycle));}
    if(cache_enabled&&cache_bytes<=cache_limit)cached[hi]=move(transformed);else if(cache_enabled){cache_enabled=false;vector<vector<Gen>>().swap(cached);}
    progress_count(++completed_actions);check_resources();
   }
   if(!reference_symmetry){
    vector<uint8_t>computed(module.stabilizer.size()),visited(automorphisms.size);computed[0]=1;visited[0]=1;for(auto g:generators)computed[module.stabilizer_index[g]]=1;for(auto g:already_invariant)computed[module.stabilizer_index[g]]=1;
    vector<uint32_t>queue{0};progress_phase("composing stabilizer actions",module.stabilizer.size());
    for(size_t at=0;at<queue.size();at++){
     auto hi=module.stabilizer_index[queue[at]];
     for(auto g:generators){auto next=automorphisms.mul(g,queue[at]);auto ni=module.stabilizer_index[next],gi=module.stabilizer_index[g];
      if(!computed[ni]){matrix_cycle_for(module.dimension,[&](size_t i){module.matrices[ni][i]=apply_matrix(module.matrices[gi],module.matrices[hi][i],field);});computed[ni]=1;}
      if(!visited[next]){visited[next]=1;queue.push_back(next);}
     }progress_count(at+1);check_resources();
    }
    if(queue.size()!=module.stabilizer.size())throw runtime_error("stabilizer action composition missed an element");
   }
   metrics.representations+=elapsed(t);t=Clock::now();
   if(!reynolds_only){
    progress_phase("primitive projector cycle basis",module.dimension);
    if(projected_basis(module,lifts,state,automorphisms,field)){
     metrics.average+=elapsed(t);metrics.projected+=module.dimension;
     if(verify_symmetry)for(auto&cycle:module.lifts)check_cycle(cycle,state.chain.gs,field);
     modules.push_back(move(module));continue;
    }
    metrics.average+=elapsed(t);t=Clock::now();
   }
   metrics.averaged+=count(protected_lifts.begin(),protected_lifts.end(),uint8_t(0));
   auto steps=reference_symmetry?vector<vector<uint32_t>>{module.stabilizer}:averaging_chain(automorphisms,module.stabilizer,section_group);
   size_t averaging_work=0,averaging_done=0;for(auto&step:steps)averaging_work+=step.size();progress_phase("factored equivariant averaging",averaging_work);
   for(auto&step:steps){
   auto&chain_basis=projection.basis;vector<int32_t>dense_row(module.dimension,-1);uint64_t dense_rows=0;for(uint32_t i=0;i<module.dimension;i++)if(!protected_lifts[i])dense_row[i]=dense_rows++;
#ifdef HUR_PACKED31
   using AverageValue=uint8_t;
#else
   using AverageValue=uint32_t;
#endif
   uint64_t dense_bytes=dense_rows*chain_basis.size*sizeof(AverageValue),resident=budget_bytes(),available=resident>=memory_limit?0:memory_limit-resident;bool dense_average=!getenv("HUR_HASH_AVERAGE")&&dense_bytes<=min<uint64_t>(256ull<<20,min(memory_limit/16,available/3));vector<AverageValue>dense_values;if(dense_average){check_resources(dense_bytes);dense_values.resize(dense_rows*chain_basis.size);}
   vector<unordered_map<WideKey,uint32_t,WideHash>>sum(module.dimension);
   for(auto h:step){
    auto hi=module.stabilizer_index[h];vector<Gen>temporary;const vector<Gen>*images;
    if(cache_enabled)images=&cached[hi];else if(!h)images=&lifts;else{temporary.resize(lifts.size());matrix_cycle_for(lifts.size(),[&](size_t i){if(!protected_lifts[i])temporary[i]=transform(lifts[i],h,state,automorphisms,field);});images=&temporary;}
    auto inv_index=module.stabilizer_index[automorphisms.inverse[h]];
    matrix_cycle_for(module.dimension,[&](size_t i){if(protected_lifts[i])return;auto dense_start=dense_average?uint64_t(dense_row[i])*chain_basis.size:0;for(auto coefficient:module.matrices[inv_index][i]){if(protected_lifts[coefficient.col])throw runtime_error("equivariant averaging mixed an induced summand");for(auto term:(*images)[coefficient.col].d){auto contribution=field.mul(coefficient.value,term.residue);if(dense_average){auto offset=chain_basis.offset[term.target];if(offset<0)throw runtime_error("averaged lift left its chain basis");auto coordinate=uint32_t(offset)+word_index[n-state.chain.gs[term.target].w][term.word];auto&value=dense_values[dense_start+coordinate];value=field.add(value,contribution);}else{auto&value=sum[i][{term.word,term.target}];value=field.add(value,contribution);}}}});
    progress_count(++averaging_done);check_resources();
   }
   uint32_t scale=field.inv(step.size()%field.p);vector<Gen>next(module.dimension);
   matrix_cycle_for(module.dimension,[&](size_t i){if(protected_lifts[i]){next[i]=move(lifts[i]);return;}Gen g{module.p,n,s,{}};
    if(dense_average){auto start=uint64_t(dense_row[i])*chain_basis.size;size_t count=0;for(uint32_t j=0;j<chain_basis.size;j++)count+=dense_values[start+j]!=0;g.d.reserve(count);for(auto block:chain_basis.blocks)for(uint32_t j=0;j<block.size;j++){auto value=dense_values[start+block.offset+j];if(value)g.d.push_back({block.gid,sector_word(block.r,block.s,j),field.mul(value,scale)});}}
    else{g.d.reserve(sum[i].size());for(auto&entry:sum[i])if(entry.second)g.d.push_back({uint32_t(entry.first.b),entry.first.a,field.mul(entry.second,scale)});normalize(g,field);}next[i]=move(g);});
   lifts=move(next);
   }
   module.lifts=move(lifts);matrix_cycle_for(module.dimension,[&](size_t i){if(protected_lifts[i]&&!verify_symmetry)return;auto coordinate=projection.coordinates_image(module.lifts[i],0,i);if(coordinate.size()!=1||coordinate[0].col!=i||coordinate[0].value!=1)throw runtime_error("equivariant averaging changed the homology class");});
   if(verify_symmetry)for(auto&cycle:module.lifts)check_cycle(cycle,state.chain.gs,field);
   if(sparse_lifts)sparsify_cycle_basis(module,state,field);
   metrics.average+=elapsed(t);
   if(verify_symmetry)for(auto h:subgroup_generators(automorphisms,module.stabilizer)){
    auto hi=module.stabilizer_index[h];for(uint32_t i=0;i<module.dimension;i++){
     auto left=transform(module.lifts[i],h,state,automorphisms,field);auto right=combination(module.lifts,module.matrices[hi][i],field);
     if(!same(left,right))throw runtime_error("averaged section failed stabilizer equivariance");
    }
   }
   modules.push_back(move(module));
  }
  uint64_t count=0;for(auto&m:modules)count+=m.dimension;for(auto beta:result.beta)count-=beta;if(count)throw runtime_error("symmetry trace lost homology generators");
  return modules;
 }
 void verify_new_module(size_t index){
  auto&module=state.modules[index];for(auto sector:module.sectors)for(uint32_t i=0;i<module.dimension;i++){
   if((i&15)==0)check_resources();
   auto id=module.ids_for(sector)[i];Gen actual{module.p,module.w,sector,boundary_terms(state.chain.gs,id)};check_cycle(actual,state.chain.gs,field);
   for(auto k:automorphisms.generators){
    auto destination=automorphisms.sector[k][sector];auto h=automorphisms.mul(automorphisms.inverse[module.section_at(destination)],automorphisms.mul(k,module.section_at(sector)));auto hi=module.stabilizer_index[h];
    Gen right{module.p,module.w,int(destination),{}};
    for(auto coefficient:module.matrices[hi][i])for(auto term:boundary_terms(state.chain.gs,module.ids_for(destination)[coefficient.col])){term.residue=field.mul(term.residue,coefficient.value);right.d.push_back(term);}normalize(right,field);
    auto left=transform(actual,k,state,automorphisms,field);
    if(!same(left,right))throw runtime_error("transported differential failed full-group equivariance");
   }
  }
 }
 void trim(){
  int first=state.chain.completed-options.k-1;if(first<=0)return;vector<int32_t>mapping(state.chain.gs.size(),-1);vector<Gen>kept;vector<Owner>owners;
  for(uint32_t i=0;i<state.chain.gs.size();i++)if(state.chain.gs[i].p>=first){mapping[i]=kept.size();kept.push_back(move(state.chain.gs[i]));owners.push_back(state.owners[i]);}
  for(auto&g:kept){if(g.p==first){vector<Term>().swap(g.d);continue;}for(auto&t:g.d){if(mapping[t.target]<0)throw runtime_error("equivariant strip lost a differential target");t.target=mapping[t.target];}}
  vector<int32_t>module_index(state.modules.size(),-1);vector<OrbitModule>modules;
  for(size_t i=0;i<state.modules.size();i++)if(state.modules[i].p>=first){module_index[i]=modules.size();for(auto&ids:state.modules[i].ids)for(auto&id:ids){if(mapping[id]<0)throw runtime_error("equivariant strip lost an orbit generator");id=mapping[id];}modules.push_back(move(state.modules[i]));}
  for(auto&owner:owners){if(owner.orbit<0)throw runtime_error("augmentation unexpectedly survived a positive strip cutoff");owner.orbit=module_index[owner.orbit];}
  state.chain.gs=move(kept);state.owners=move(owners);state.modules=move(modules);state.chain.window=true;
 }
 vector<uint64_t>advance(int n){
  if(state.chain.completed!=n-1)throw runtime_error("equivariant prefix is incomplete");strip_window_state=state.chain.window;
  auto orbits=automorphisms.orbits(n);vector<vector<OrbitModule>>results(orbits.size());vector<Metrics>metrics(orbits.size());
  auto work=work_directory/("n"+to_string(n));size_t source_count=state.chain.gs.size();auto work_source=hash_number(hash_number(state.chain.fingerprint,source_count),state.modules.size());auto work_path=[&](int s){return work/("orbit_"+to_string(s)+".bin");};
  // Sector workers read only the previous weight. New modules are appended
  // after every representative has finished, in deterministic orbit order.
  uint64_t largest=1;int first_q=max(1,n-options.k)-1;
  for(auto&orbit:orbits){Basis b(state.chain.gs,first_q,n,orbit.representative);largest=max<uint64_t>(largest,b.size);if(first_q+1<n){Basis next(state.chain.gs,first_q+1,n,orbit.representative);largest=max<uint64_t>(largest,next.size);}}
  auto resident=budget_bytes(),available=resident>=memory_limit?0:memory_limit-resident;vector<uint64_t>costs;
  for(auto&orbit:orbits){Basis b(state.chain.gs,first_q,n,orbit.representative);costs.push_back(max<uint64_t>(64ull<<20,uint64_t(b.size)*2048));}
  sort(costs.begin(),costs.end(),greater<uint64_t>());
  const size_t limit=min<size_t>(options.sector_worker_budget(),costs.size());
  int workers=0;
  uint64_t used=0;
  for(size_t i=0;i<limit;i++){
   if(costs[i]>available-used)break;
   used+=costs[i];
   workers++;
  }
  workers=max(1,workers);
  ProgressHub hub("equivariant",n,options.n,workers,Clock::now());hub.set_total(orbits.size());
  parallel_for(orbits.size(),workers,[&](size_t i){auto s=orbits[i].representative;SectorActivity activity(hub,s);if(!work_directory.empty()){auto path=work_path(s);if(filesystem::exists(path)){hub.sector_saved(s,true);return;}auto modules=representative(orbits[i],n,metrics[i]);progress_phase("saving orbit checkpoint",modules.size());save_orbit_work(path,modules,work_config,work_source,n,s,field.p);}else results[i]=representative(orbits[i],n,metrics[i]);hub.sector_saved(s);});
  contributions.clear();last={};last.solved_sectors=orbits.size();last.all_sectors=weight_sectors(n).size();vector<uint64_t>beta(options.k+1);
  hub.set_stage("transporting differentials");SectorActivity assembly(hub,-1);progress_phase("transported orbit modules",results.size());
  auto t=Clock::now();size_t first_new=state.modules.size();
  for(size_t oi=0;oi<results.size();oi++){auto&per_orbit=results[oi];if(!work_directory.empty())per_orbit=load_orbit_work(work_path(orbits[oi].representative),work_config,work_source,n,orbits[oi].representative,field.p,automorphisms,source_count);for(auto&module:per_orbit){
   beta[n-module.p]+=uint64_t(module.dimension)*module.sectors.size();size_t module_id=state.modules.size();for(auto sector:module.sectors)contributions.push_back({uint32_t(sector),uint32_t(n-module.p),uint32_t(module.dimension)});
   for(auto sector:module.sectors){auto&ids=module.ids_for(sector);ids.reserve(module.dimension);for(uint32_t i=0;i<module.dimension;i++){
    #if defined(HUR_S7_RUN) || defined(HUR_VIRTUAL_SYMMETRY)
    Gen cycle=sector==module.representative?move(module.lifts[i]):Gen{module.p,n,sector,{}};
#else
    auto cycle=transform(module.lifts[i],module.section_at(sector),state,automorphisms,field);
#endif
    if(state.chain.gs.size()>=UINT32_MAX)throw runtime_error("symmetry generator index limit");ids.push_back(state.chain.gs.size());state.owners.push_back({int32_t(module_id),module.position(sector),i});state.chain.gs.push_back(move(cycle));
   }}vector<Gen>().swap(module.lifts);state.modules.push_back(move(module));
  }vector<OrbitModule>().swap(per_orbit);progress_count(oi+1);}
  if(verify_symmetry){VirtualBoundaryScope virtual_maps(state,automorphisms,field);progress_phase("verifying differential squares and group action",state.modules.size()-first_new);for(size_t i=first_new;i<state.modules.size();i++){verify_new_module(i);progress_count(i-first_new+1);}}
  last.transport=elapsed(t);for(auto&m:metrics){last.solve+=m.solve;last.quotient+=m.quotient;last.representations+=m.representations;last.average+=m.average;last.projected+=m.projected;last.averaged+=m.averaged;}
  for(auto&g:state.chain.gs)last.terms+=g.d.size();state.chain.completed=n;state.chain.history.push_back(beta);state.chain.fingerprint=hash_number(state.chain.fingerprint,n);trim();
#ifdef __GLIBC__
  malloc_trim(0);
#endif
  return beta;
 }
 void save(const filesystem::path&path,uint64_t config){
  BinaryWriter w(path);write_header(w,
#if defined(HUR_S7_RUN) || defined(HUR_VIRTUAL_SYMMETRY)
  "equivariant_representatives",
#else
  "equivariant",
#endif
  config,0,0,0,field.p);w.var(automorphisms.size);w.var(options.k);w.var(state.chain.completed);w.var(state.chain.window);w.u64(state.chain.fingerprint);
  w.var(state.chain.history.size());for(auto&row:state.chain.history){w.var(row.size());for(auto x:row)w.var(x);}
  w.var(state.chain.gs.size());for(auto&g:state.chain.gs)write_gen(w,g);
  w.var(state.modules.size());for(auto&m:state.modules){w.var(m.p);w.var(m.w);w.var(m.representative);w.var(m.dimension);w.var(m.sectors.size());for(auto sector:m.sectors){w.var(sector);w.var(m.section_at(sector));for(auto id:m.ids_for(sector))w.var(id);}w.var(m.stabilizer.size());for(size_t h=0;h<m.stabilizer.size();h++){w.var(m.stabilizer[h]);for(auto&column:m.matrices[h]){w.var(column.size());for(auto x:column){w.var(x.col);w.var(x.value);}}}}
  w.finish();
 }
 void load(const filesystem::path&path,uint64_t config){
  if(!filesystem::exists(path))return;string kind="equivariant";{BinaryReader probe(path);probe.text();kind=probe.text();if(kind!="equivariant"&&kind!="equivariant_representatives")throw runtime_error("unsupported equivariant checkpoint");}BinaryReader r(path);bool packed=read_header(r,kind,config,0,0,0,field.p);
  if(r.var()!=automorphisms.size||r.var()!=unsigned(options.k))throw runtime_error("equivariant checkpoint symmetry mismatch");state.chain.completed=r.var();state.chain.window=r.var();state.chain.fingerprint=r.u64();auto count=r.var();if(count!=unsigned(state.chain.completed))throw runtime_error("equivariant checkpoint history mismatch");state.chain.history.resize(count);
  for(auto&row:state.chain.history){if(r.var()!=unsigned(options.k+1))throw runtime_error("equivariant checkpoint width mismatch");row.resize(options.k+1);for(auto&x:row)x=r.var();}
  vector<uint32_t>representatives(automorphisms.products);iota(representatives.begin(),representatives.end(),0);for(uint32_t a=0;a<automorphisms.products;a++)for(uint32_t h=0;h<automorphisms.size;h++)representatives[a]=min(representatives[a],automorphisms.sector[h][a]);
  count=r.var();check_resources(count*sizeof(Gen));state.chain.gs.clear();state.chain.gs.reserve(count);for(size_t i=0;i<count;i++){auto g=read_gen(r,packed);for(auto&t:g.d)if(t.target>=i)throw runtime_error("equivariant checkpoint differential target mismatch");
#if defined(HUR_S7_RUN) || defined(HUR_VIRTUAL_SYMMETRY)
   if(unsigned(g.s)!=representatives.at(g.s))vector<Term>().swap(g.d);
#endif
   state.chain.gs.push_back(move(g));}
  state.owners.assign(count,{});auto modules=r.var();state.modules.resize(modules);
  for(uint32_t mi=0;mi<modules;mi++){auto&m=state.modules[mi];m.p=r.var();m.w=r.var();m.representative=r.var();m.dimension=r.var();auto sectors=r.var();m.section.resize(sectors);m.ids.resize(sectors);for(size_t j=0;j<sectors;j++){int s=r.var();if(unsigned(s)>=automorphisms.products)throw runtime_error("equivariant product index mismatch");m.sectors.push_back(s);m.section[j]=r.var();if(m.section[j]>=automorphisms.size)throw runtime_error("equivariant transporter index mismatch");m.ids[j].resize(m.dimension);for(uint32_t i=0;i<m.dimension;i++){auto id=r.var();if(id>=count||state.owners[id].orbit>=0)throw runtime_error("equivariant owner index mismatch");m.ids[j][i]=id;state.owners[id]={int32_t(mi),uint32_t(j),i};}}
   auto stabilizers=r.var();m.stabilizer.resize(stabilizers);m.stabilizer_index.assign(automorphisms.size,-1);m.matrices.resize(stabilizers,vector<vector<Entry>>(m.dimension));for(uint32_t h=0;h<stabilizers;h++){auto k=r.var();if(k>=automorphisms.size)throw runtime_error("equivariant stabilizer index mismatch");m.stabilizer[h]=k;m.stabilizer_index[k]=h;for(auto&column:m.matrices[h]){auto length=r.var();column.reserve(length);for(size_t j=0;j<length;j++){auto col=r.var(),value=r.var();if(col>=m.dimension||value>=field.p)throw runtime_error("equivariant representation entry mismatch");column.push_back({uint32_t(col),uint32_t(value)});}}}
  }r.finish();
 }
};

vector<Component>equivariant_components(const Options&o){
 map<vector<int>,cpp_int>coefficients;
 if(o.space=="whole")coefficients[whole_blocks(o.d)]=1;
 else if(group_family==GroupFamily::catalog){for(uint32_t i=0;i<finite_instance->components.size();i++)if(finite_instance->components[i].coefficient)coefficients[{int(i)}]=finite_instance->components[i].coefficient;}
 else if(group_family==GroupFamily::dihedral){for(int r=1;r<=o.d;r++)if(o.d%r==0){int index=o.d/r;coefficients[{r}]=mobius_integer(index)*index;}}
 else{vector<int>parts;integer_partitions(o.d,o.d,parts,[&](const vector<int>&partition){map<int,int>multiplicities;cpp_int denominator=1;vector<int>key;for(auto size:partition){denominator*=factorial_big(size);multiplicities[size]++;if(size>1)key.push_back(size);}for(auto [size,count]:multiplicities){(void)size;denominator*=factorial_big(count);}if(key.empty())return;auto count=factorial_big(o.d)/denominator;auto mu=factorial_big(partition.size()-1);if(partition.size()%2==0)mu=-mu;coefficients[key]+=count*mu;});}
 if(o.full_without_main)for(auto it=coefficients.begin();it!=coefficients.end();)if(main_blocks(it->first,o.d))it=coefficients.erase(it);else ++it;
 vector<Component>out;for(auto&[blocks,coefficient]:coefficients)if(coefficient){Component c;c.blocks=blocks;c.coefficient=coefficient;c.tag=group_family==GroupFamily::catalog?instance_name(o.d)+"_H"+to_string(blocks.at(0)):string(group_family==GroupFamily::dihedral?"D":"")+blocks_tag(blocks);c.config=hash_string(1469598103934665603ull,(group_family==GroupFamily::catalog?"FiniteEquivariantV1|"+instance_name(o.d)+"|"+to_string(finite_instance->digest)+"|":string("EquivariantV1|"))+c.tag+"|k"+to_string(o.k)+"|"+coefficient_tag(o.prime)+(affine_symmetry?"|affine":cyclic_symmetry?"|cyclic":internal_symmetry?"|internal":"|normalizer")+(sparse_lifts?"|sparseLiftsV1":""));c.path=o.directory/("component_"+c.tag+"_k"+to_string(o.k)+"_"+coefficient_tag(o.prime))/"state_symmetry.bin";out.push_back(move(c));}return out;
}
} // namespace equivariant

