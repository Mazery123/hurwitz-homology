#pragma once

namespace equivariant {
struct Automorphisms {
 uint32_t size=0,products=0;
 vector<vector<uint32_t>>letter,sector;
 vector<uint32_t>multiply,inverse;
 vector<uint32_t>generators,orbit_position;
 uint32_t mul(uint32_t a,uint32_t b)const{return multiply[size_t(a)*size+b];}
 explicit Automorphisms(bool internal_only=false,bool cyclic_only=false,bool affine_only=false,uint32_t prime=0){
  map<vector<uint32_t>,uint32_t>index;
  auto insert=[&](vector<uint32_t>v){if(!index.count(v)){index[v]=letter.size();letter.push_back(move(v));}};
  if(group_family==GroupFamily::catalog){
   for(auto action:finite_instance->components[partition_blocks.at(0)].automorphisms)insert(move(action));
   // Averaging requires an invertible group order. In bad characteristic,
   // retain a verified prime-to-p subgroup instead of dividing by zero.
   if(prime&&letter.size()%prime==0){
    auto compose=[&](uint32_t a,uint32_t b){vector<uint32_t>v(alphabet);for(int j=0;j<alphabet;j++)v[j]=letter[a][letter[b][j]];return index.at(v);};
    auto closure=[&](const vector<uint32_t>&generators){vector<uint8_t>seen(letter.size());vector<uint32_t>out{0};seen[0]=1;for(size_t i=0;i<out.size();i++)for(auto g:generators){auto h=compose(g,out[i]);if(!seen[h]){seen[h]=1;out.push_back(h);}}sort(out.begin(),out.end());return out;};
    vector<uint32_t>chosen{0},generators;uint32_t best=0;size_t best_order=1;
    for(uint32_t a=1;a<letter.size();a++){auto c=closure({a});if(c.size()%prime&&c.size()>best_order){best=a;best_order=c.size();}}
    if(best)generators.push_back(best);chosen=closure(generators);
    for(uint32_t a=1;a<letter.size();a++)if(!binary_search(chosen.begin(),chosen.end(),a)){auto trial=generators;trial.push_back(a);auto c=closure(trial);if(c.size()%prime){generators=move(trial);chosen=move(c);}}
    vector<vector<uint32_t>>kept;for(auto a:chosen)kept.push_back(move(letter[a]));letter=move(kept);index.clear();for(uint32_t a=0;a<letter.size();a++)index[letter[a]]=a;
   }
  }else if(group_family==GroupFamily::dihedral){
   int m=group->degree;
   for(int u=0;u<m;u++)if(gcd(u,m)==1&&(!cyclic_only||u==1||m==1))for(int v=0;v<m;v++){
    vector<uint32_t>permutation(m);for(int a=0;a<m;a++)permutation[a]=(u*a+v)%m;insert(move(permutation));
   }
  }else if(internal_only||cyclic_only||affine_only){
   for(uint32_t h=0;h<group->order;h++){
    if(cyclic_only||affine_only){bool allowed=true;for(size_t block=0;block<group->blocks.size();block++){
      int start=group->starts[block],length=group->blocks[block],shift=group->perms[size_t(h)*group->degree+start]-start;
      int slope=1;if(affine_only){slope=(group->perms[size_t(h)*group->degree+start+1]-start-shift+length)%length;allowed&=gcd(slope,length)==1;}
      for(int i=0;i<length;i++)allowed&=group->perms[size_t(h)*group->degree+start+i]==start+(slope*i+shift)%length;
     }if(!allowed)continue;}
    vector<uint32_t>permutation(alphabet);
    for(int a=0;a<alphabet;a++){auto image=group_mul[group_mul[h][letters[a]]][group_inv[h]];auto at=find(letters.begin(),letters.end(),image);if(at==letters.end())throw runtime_error("conjugation left alphabet");permutation[a]=at-letters.begin();}insert(move(permutation));
   }
  }else{
   if(group->degree>6)throw runtime_error("symmetry prototype currently supports symmetric degree <=6");
   int d=group->degree;vector<pair<int,int>>pairs;vector<int>which(d*d,-1);
   for(int a=0;a<alphabet;a++){
    int first=-1,last=-1;auto g=letters[a];for(int i=0;i<d;i++)if(group->perms[size_t(g)*d+i]!=i){if(first<0)first=i;last=i;}
    pairs.push_back({first,last});which[first*d+last]=which[last*d+first]=a;
   }
   vector<int>permutation(d);iota(permutation.begin(),permutation.end(),0);
   do{vector<uint32_t>action;bool closed=true;for(auto [a,b]:pairs){int image=which[permutation[a]*d+permutation[b]];if(image<0){closed=false;break;}action.push_back(image);}if(closed)insert(move(action));}while(next_permutation(permutation.begin(),permutation.end()));
  }
  // Too many symmetries for the dense tables below: fall back to no symmetry reduction.
  if(letter.size()>2048){vector<uint32_t>identity(alphabet);iota(identity.begin(),identity.end(),0);letter.assign(1,identity);index.clear();index[identity]=0;logline("SYMMETRY group too large; running without symmetry reduction");}
  size=letter.size();products=group->order;if(!size)throw runtime_error("empty symmetry group");
  vector<uint32_t>identity(alphabet);iota(identity.begin(),identity.end(),0);if(letter[0]!=identity)throw runtime_error("symmetry identity must have index zero");
  multiply.resize(uint64_t(size)*size);inverse.resize(size);
  for(uint32_t a=0;a<size;a++)for(uint32_t b=0;b<size;b++){
   vector<uint32_t>v(alphabet);for(int j=0;j<alphabet;j++)v[j]=letter[a][letter[b][j]];
   auto at=index.find(v);if(at==index.end())throw runtime_error("automorphism group is not closed");multiply[size_t(a)*size+b]=at->second;if(!at->second)inverse[a]=b;
  }
  // Build the action on products from generator edges, checking all relations.
  sector.assign(size,vector<uint32_t>(products));
  for(uint32_t k=0;k<size;k++){
   vector<uint8_t>seen(products);vector<uint32_t>queue{0};seen[0]=1;
   for(size_t i=0;i<queue.size();i++)for(int a=0;a<alphabet;a++){
    auto g=queue[i],next=group_mul[g][letters[a]],image=group_mul[sector[k][g]][letters[letter[k][a]]];
    if(!seen[next]){seen[next]=1;sector[k][next]=image;queue.push_back(next);}else if(sector[k][next]!=image)throw runtime_error("rack automorphism did not extend to product group");
   }
   if(queue.size()!=products)throw runtime_error("letters do not generate product group");
  }
  vector<uint8_t>generated(size);generated[0]=1;
  for(uint32_t candidate=1;candidate<size;candidate++)if(!generated[candidate]){
   generators.push_back(candidate);vector<uint32_t>queue{0};fill(generated.begin(),generated.end(),0);generated[0]=1;
   for(size_t i=0;i<queue.size();i++)for(auto generator:generators){auto v=mul(generator,queue[i]);if(!generated[v]){generated[v]=1;queue.push_back(v);}}
  }
  orbit_position.resize(products);vector<uint8_t>visited(products);for(uint32_t s=0;s<products;s++)if(!visited[s]){vector<uint32_t>v;for(uint32_t k=0;k<size;k++)v.push_back(sector[k][s]);sort(v.begin(),v.end());v.erase(unique(v.begin(),v.end()),v.end());for(uint32_t j=0;j<v.size();j++){visited[v[j]]=1;orbit_position[v[j]]=j;}}
 }
 uint64_t word(uint32_t k,uint64_t value,int length)const{
  if(!k)return value;
  const uint32_t*lk=letter[k].data();
  const uint32_t alpha=uint32_t(alphabet);
  uint64_t out=0,mult=1;
  if(value<=UINT32_MAX){
   uint32_t v=uint32_t(value);
   for(int j=0;j<length;j++){uint32_t q=v/alpha;uint32_t r=v-q*alpha;v=q;out+=uint64_t(lk[r])*mult;mult*=alpha;}
  }else{
   for(int j=0;j<length;j++){uint64_t q=value/alpha;uint32_t r=uint32_t(value-q*alpha);value=q;out+=uint64_t(lk[r])*mult;mult*=alpha;}
  }
  return out;
 }
 struct ProductOrbit {int representative;vector<int>sectors;vector<uint32_t>section;  // section[i] maps the representative to sectors[i]
vector<uint32_t>stabilizer;};
 vector<ProductOrbit>orbits(int n)const{
  vector<ProductOrbit>out;vector<uint8_t>seen(products);
  for(auto s:weight_sectors(n))if(!seen[s]){
   ProductOrbit orbit{s,{},{},{}};vector<pair<int,uint32_t>>members;
   for(uint32_t k=0;k<size;k++){int image=sector[k][s];if(image==s)orbit.stabilizer.push_back(k);if(!seen[image]){seen[image]=1;members.push_back({image,k});}}
   sort(members.begin(),members.end());for(auto[image,k]:members){orbit.sectors.push_back(image);orbit.section.push_back(k);}out.push_back(move(orbit));
  }return out;
 }
};

inline void normalize(Gen&g,Field f){
 hur_profile::Scope profile(hur_profile::normalize);
 if(g.d.size()<=1){if(g.d.size()==1&&!g.d[0].residue)g.d.clear();return;}
#if defined(HUR_PACKED31) && !defined(HUR_S7_RUN)
 sort(g.d.begin(),g.d.end(),[](const Term&a,const Term&b){
  uint64_t ka=(uint64_t(a.target)<<32)|uint64_t(a.word);
  uint64_t kb=(uint64_t(b.target)<<32)|uint64_t(b.word);
  return ka<kb;
 });
#else
 sort(g.d.begin(),g.d.end(),[](const Term&a,const Term&b){return a.target!=b.target?a.target<b.target:a.word<b.word;});
#endif
 size_t used=0;
 for(auto t:g.d){if(used&&g.d[used-1].target==t.target&&g.d[used-1].word==t.word)g.d[used-1].residue=f.add(g.d[used-1].residue,t.residue);else g.d[used++]=t;}
 size_t nz=0;for(size_t i=0;i<used;i++)if(g.d[i].residue)g.d[nz++]=g.d[i];g.d.resize(nz);
}
inline bool same(const Gen&a,const Gen&b){if(a.p!=b.p||a.w!=b.w||a.s!=b.s||a.d.size()!=b.d.size())return false;for(size_t i=0;i<a.d.size();i++)if(a.d[i].target!=b.d[i].target||a.d[i].word!=b.d[i].word||a.d[i].residue!=b.d[i].residue)return false;return true;}
inline Gen combination(const vector<Gen>&vectors,const vector<Entry>&coefficients,Field f){
 hur_profile::Scope profile(hur_profile::combination);
 if(vectors.empty())throw runtime_error("empty homology combination");Gen result{vectors[0].p,vectors[0].w,vectors[0].s,{}};
 for(auto c:coefficients)for(auto t:vectors[c.col].d){t.residue=f.mul(t.residue,c.value);result.d.push_back(t);}normalize(result,f);return result;
}

struct OrbitModule {
 int p=0,w=0,representative=0;uint32_t dimension=0;
 vector<int>sectors;vector<uint32_t>section,stabilizer;
 vector<int32_t>stabilizer_index;
 vector<vector<uint32_t>>ids;
 // matrices[h][i] is column i of the stabilizer representation.
 vector<vector<vector<Entry>>>matrices;
 vector<Gen>lifts;
 uint32_t position(int s)const{auto at=lower_bound(sectors.begin(),sectors.end(),s);if(at==sectors.end()||*at!=s)throw runtime_error("sector left orbit");return at-sectors.begin();}
 uint32_t section_at(int s)const{return section[position(s)];}
 vector<uint32_t>&ids_for(int s){return ids[position(s)];}
 const vector<uint32_t>&ids_for(int s)const{return ids[position(s)];}
};
struct Owner {int32_t orbit=-1;uint32_t position=0,index=0;};
struct EquivariantState {
 State chain;vector<OrbitModule>modules;vector<Owner>owners{{}};
};

inline Gen transform(const Gen&input,uint32_t k,const EquivariantState&state,const Automorphisms&automorphisms,Field f){
 hur_profile::Scope profile(hur_profile::transform);
 if(!k)return input;Gen out{input.p,input.w,int(automorphisms.sector[k][input.s]),{}};
 out.d.reserve(input.d.size());
 uint32_t last_target=UINT32_MAX;
 int cached_length=0;
 bool cached_trivial=false;
 const vector<uint32_t>*cached_ids=nullptr;
 const vector<Entry>*cached_col=nullptr;
 for(auto t:input.d){
  uint32_t target=uint32_t(t.target);
  if(target!=last_target){
   last_target=target;
   cached_length=input.w-state.chain.gs[target].w;
   auto owner=state.owners[target];
   if(owner.orbit<0){
    if(state.chain.gs[target].w||state.chain.gs[target].p)throw runtime_error("missing generator action");
    cached_trivial=true;
   }else{
    cached_trivial=false;
    auto&module=state.modules[owner.orbit];
    auto destination=automorphisms.sector[k][module.sectors[owner.position]];
    auto position=automorphisms.orbit_position[destination];
    auto h=automorphisms.mul(automorphisms.inverse[module.section[position]],automorphisms.mul(k,module.section[owner.position]));
    auto hi=module.stabilizer_index[h];if(hi<0)throw runtime_error("transport did not land in stabilizer");
    cached_ids=&module.ids[position];
    cached_col=&module.matrices[hi][owner.index];
   }
  }
  auto word=automorphisms.word(k,t.word,cached_length);
  if(cached_trivial){out.d.push_back({target,word,t.residue});}
  else{
   for(auto c:*cached_col)out.d.push_back({(*cached_ids)[c.col],word,f.mul(t.residue,c.value)});
  }
 }
 normalize(out,f);return out;
}

struct VirtualBoundaryScope{
#if defined(HUR_S7_RUN) || defined(HUR_VIRTUAL_SYMMETRY)
 static constexpr size_t CACHE_SIZE=32;
 const EquivariantState&state;const Automorphisms&automorphisms;Field f;
 array<uint32_t,CACHE_SIZE>cached_ids;array<Gen,CACHE_SIZE>cached_gens;
 VirtualBoundaryScope*previous;const vector<Term>&(*old_provider)(const vector<Gen>&,uint32_t);inline static thread_local VirtualBoundaryScope*active=nullptr;
 VirtualBoundaryScope(const EquivariantState&s,const Automorphisms&a,Field field):state(s),automorphisms(a),f(field),previous(active),old_provider(boundary_provider){cached_ids.fill(UINT32_MAX);active=this;boundary_provider=read;}
 ~VirtualBoundaryScope(){active=previous;boundary_provider=old_provider;}
 static const vector<Term>&read(const vector<Gen>&gs,uint32_t id){
  auto&self=*active;if(&gs!=&self.state.chain.gs)return gs[id].d;
  auto owner=self.state.owners[id];if(owner.orbit<0)return gs[id].d;
  auto&m=self.state.modules[owner.orbit];if(owner.position==0)return gs[id].d;
  auto&base=gs[m.ids[0][owner.index]];if(base.d.empty())return base.d;
  size_t slot=id&(CACHE_SIZE-1);
  if(self.cached_ids[slot]!=id){self.cached_gens[slot]=transform(base,m.section[owner.position],self.state,self.automorphisms,self.f);self.cached_ids[slot]=id;}
  return self.cached_gens[slot].d;
 }
#else
 VirtualBoundaryScope(const EquivariantState&,const Automorphisms&,Field){}
#endif
};
// Sparse forward reduction modulo a row echelon space. The priority queue
inline bool virtual_parallel_hook=[](){parallel_context_hooks.push_back([]()->ParallelContext{
#if defined(HUR_S7_RUN) || defined(HUR_VIRTUAL_SYMMETRY)
 auto active=VirtualBoundaryScope::active;if(active){auto state=&active->state;auto aut=&active->automorphisms;auto f=active->f;return [state,aut,f](const ParallelBody&body){VirtualBoundaryScope scope(*state,*aut,f);body();};}
#endif
 return [](const ParallelBody&body){body();};});return true;}();
// visits touched coordinates only; the workspace is reused across projections.
struct Reducer {
 const Echelon&e;Field f;vector<uint32_t>sum,stamp;uint32_t epoch=0;
 Reducer(const Echelon&space):e(space),f(space.f),sum(space.ncols),stamp(space.ncols){}
 vector<Entry>reduce(const vector<Entry>&input){
  if(getenv("HUR_SPARSE_BITMAP")){
   struct Workspace{vector<uint32_t>sum;SparseFrontier frontier;Workspace(uint32_t n):sum(n),frontier(n){}};static thread_local unique_ptr<Workspace>work;
   if(!work||work->sum.size()!=e.ncols){check_resources(uint64_t(e.ncols)*5);work=make_unique<Workspace>(e.ncols);}auto&w=*work;
   auto add=[&](uint32_t j,uint32_t value){auto v=f.add(w.sum[j],value);w.sum[j]=v;if(v)w.frontier.insert(j);else w.frontier.erase(j);};for(auto x:input)add(e.column_order[x.col],x.value);vector<Entry>out;
   while(!w.frontier.empty()){auto j=w.frontier.pop_first();auto value=w.sum[j];w.sum[j]=0;auto pi=e.pivot[j];if(pi<0){out.push_back({e.inverse_column_order[j],value});continue;}auto&row=e.rows[pi];for(size_t k=1;k<row.size();k++)add(row[k].col,f.sub(0,f.mul(value,row[k].value)));}
   sort(out.begin(),out.end(),[](auto a,auto b){return a.col<b.col;});return out;
  }
  if(++epoch==0){fill(stamp.begin(),stamp.end(),0);epoch=1;}
  priority_queue<uint32_t,vector<uint32_t>,greater<uint32_t>>queue;
  auto add=[&](uint32_t j,uint32_t value){if(!value)return;if(stamp[j]!=epoch){stamp[j]=epoch;sum[j]=0;queue.push(j);}sum[j]=f.add(sum[j],value);};
  for(auto x:input)add(e.column_order[x.col],x.value);vector<Entry>out;
  while(!queue.empty()){
   auto j=queue.top();queue.pop();auto value=sum[j];if(!value)continue;
   if(e.pivot[j]<0){out.push_back({e.inverse_column_order[j],value});continue;}
   auto&row=e.rows[e.pivot[j]];for(size_t i=1;i<row.size();i++)add(row[i].col,f.sub(0,f.mul(value,row[i].value)));
  }sort(out.begin(),out.end(),[](auto x,auto y){return x.col<y.col;});return out;
 }
};

struct HomologyProjector {
 Basis basis;vector<int32_t>free_index,homology_index;
 unique_ptr<Echelon>image;unique_ptr<Reducer>reducer;
 vector<vector<Entry>>direct_columns;uint32_t direct_dimension=0;bool direct=false;Field direct_field;
 shared_ptr<ChainOracle>oracle;
 HomologyProjector(const vector<Gen>&gs,SymStage&stage,const vector<Candidate>&cycles,Field f)
  :basis(gs,stage.p-1,stage.w,stage.s),free_index(basis.size,-1),homology_index(stage.free.size(),-1){
  source=&gs;
  if(stage.oracle){oracle=move(stage.oracle);return;}
  for(uint32_t i=0;i<stage.free.size();i++)free_index[stage.free[i]]=i;
  for(uint32_t i=0;i<cycles.size();i++){auto pos=free_index[cycles[i].free];if(pos<0)throw runtime_error("homology free coordinate left initial kernel");homology_index[pos]=i;}
  if(stage.quotient){
   direct=true;direct_dimension=cycles.size();direct_field=f;direct_columns.resize(stage.free.size());auto&q=*stage.quotient;
   if(q.generators.size()!=cycles.size())throw runtime_error("chain cancellation quotient dimension mismatch");
   for(size_t i=0;i<q.generators.size();i++){auto position=free_index.at(q.generators[i]);if(position<0||homology_index[position]<0)throw runtime_error("chain cancellation quotient basis mismatch");auto h=uint32_t(homology_index[position]);for(auto x:q.functionals[i]){auto j=free_index.at(x.col);if(j<0)throw runtime_error("chain cancellation functional left kernel coordinates");direct_columns[j].push_back({h,x.value});}}
   stage.quotient.reset();return;
  }
  image=make_unique<Echelon>(f,stage.free.size(),false);
  // The homology basis uses the complement of the independent coordinate
  // rows selected above. With a reordered elimination these need not be the
  // lexicographically first image coordinates: pivot on that complement's
  // opposite coordinates explicitly, and retain this order during reduction.
  image->inverse_column_order.clear();
  for(uint32_t i=0;i<homology_index.size();i++)if(homology_index[i]<0)image->inverse_column_order.push_back(i);
  for(uint32_t i=0;i<homology_index.size();i++)if(homology_index[i]>=0)image->inverse_column_order.push_back(i);
  for(uint32_t i=0;i<image->ncols;i++)image->column_order[image->inverse_column_order[i]]=i;
  image->ordering_initialized=true;
  if(!stage.pivot_columns.empty()){
   vector<int32_t>column_index(stage.domain_columns,-1);for(uint32_t i=0;i<stage.pivot_columns.size();i++)column_index[stage.pivot_columns[i]]=i;
   vector<vector<Entry>>columns(stage.pivot_columns.size());
   for(uint32_t i=0;i<stage.matrix.size();i++)for(auto x:stage.matrix[i])if(column_index[x.col]>=0)columns[column_index[x.col]].push_back({i,x.value});
   vector<uint32_t>ids(columns.size());iota(ids.begin(),ids.end(),0);image->eliminate(columns,ids,"symmetry quotient image");
  }
  for(uint32_t i=0;i<homology_index.size();i++)if((image->pivot[image->column_order[i]]<0)!=(homology_index[i]>=0))throw runtime_error("homology projection pivot profile mismatch");
  reducer=make_unique<Reducer>(*image);
 }
 // Source generator weights are supplied separately to avoid storing a second
 // copy of the resolution inside each projector.
 const vector<Gen>*source=nullptr;
 int sym_source_weights(uint32_t target)const{return source->at(target).w;}
 vector<Entry>coordinates(const Gen&cycle){
  if(oracle)return oracle->coordinates(cycle);
  vector<Entry>input;input.reserve(cycle.d.size());
  for(auto t:cycle.d){auto offset=basis.offset[t.target];if(offset<0)throw runtime_error("transported cycle left basis");auto coordinate=uint64_t(offset)+word_index[cycle.w-sym_source_weights(t.target)][t.word];auto index=free_index.at(coordinate);if(index>=0)input.push_back({uint32_t(index),uint32_t(t.residue)});}
  if(direct){vector<uint32_t>sum(direct_dimension);for(auto x:input)for(auto c:direct_columns[x.col])sum[c.col]=direct_field.add(sum[c.col],direct_field.mul(x.value,c.value));vector<Entry>out;for(uint32_t i=0;i<sum.size();i++)if(sum[i])out.push_back({i,sum[i]});return out;}
  auto remainder=reducer->reduce(input);vector<Entry>result;result.reserve(remainder.size());for(auto x:remainder){auto i=homology_index[x.col];if(i<0)throw runtime_error("cycle has unclassified homology coordinate");result.push_back({uint32_t(i),x.value});}sort(result.begin(),result.end(),[](auto a,auto b){return a.col<b.col;});return result;
 }
 vector<Entry>coordinates_image(const Gen&cycle,uint32_t h,uint32_t from){return oracle?oracle->coordinates_image(cycle,h,from):coordinates(cycle);}
};
} // namespace equivariant
