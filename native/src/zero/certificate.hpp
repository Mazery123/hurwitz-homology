#pragma once
namespace zerocert {
using namespace equivariant;
struct Settings {string backend="hybrid";int start=-1,trials=2;uint64_t seed=734921;double oversampling=1.35;bool reduced=true,cache=true;filesystem::path workdir;};
struct PlainContext:ReducedChainContext {
 PlainContext(const EquivariantState&s,const Automorphisms&a,Field f):ReducedChainContext(s,a,f){}
 shared_ptr<TranslationBasis>basis(int q,int n,int s)override{auto out=make_shared<TranslationBasis>(state.chain.gs,q,n,s,true);out->ids.resize(out->full.size);iota(out->ids.begin(),out->ids.end(),0);for(uint32_t j=0;j<out->full.size;j++)out->reduced[j]=j;return out;}
 vector<Entry>project(const Gen&,const TranslationBasis&,int)const override{throw runtime_error("unused plain transfer");}
 Gen lift(const vector<Entry>&,const TranslationBasis&,int,int,int)const override{throw runtime_error("unused plain lift");}
 vector<vector<Entry>>matrix(const TranslationBasis&a,const TranslationBasis&b,int,const vector<uint32_t>&rows)const override{return strip_matrix(state.chain.gs,a.full,b.full,rows,a.weight,f,sector_shuffle());}
};
struct Record {string label;uint32_t sector=0,character=0,multiplicity=1,dimension=0;uint64_t upper=0;Rank first,second;};
struct Bound {uint64_t value=0;bool exact=true;vector<Record>records;};
inline Record complex_bound(shared_ptr<ReducedChainContext>context,int n,int s,int k,int character,const string&label,const Settings&settings,const Blas&blas,bool exact,uint64_t budget=0){
 int q=max(1,n-k)-1;auto middle=context->basis(q,n,s),higher=context->basis(q+1,n,s);uint32_t dimension=middle->ids.size();if(budget>dimension)throw runtime_error("proper-sector dimension exceeds chain dimension");
 vector<vector<Entry>>first;
 if(q>0){auto lower=context->basis(q-1,n,s);vector<uint32_t>ids(lower->ids.size());iota(ids.begin(),ids.end(),0);first=context->matrix(*middle,*lower,character,ids);}
 Record best;best.upper=UINT64_MAX;auto seed=mix64(settings.seed^uint64_t(n)*1000003^uint64_t(s)*70001^uint64_t(character)*193);
 uint64_t first_nnz=0;for(auto&row:first)first_nnz+=row.size();bool sparse_first=settings.backend=="sparse"||(settings.backend=="hybrid"&&first_nnz<=uint64_t(max(1u,dimension))*64);
 logline("ZERO_MATRIX n="+to_string(n)+" sector="+to_string(s)+" kind="+label+" rows="+to_string(first.size())+" columns="+to_string(dimension)+" nnz="+to_string(first_nnz)+" strategy="+(sparse_first?"sparse_sampling":"blocked_dense"),true);
 for(int attempt=0;attempt<(exact?1:settings.trials);attempt++){
  Record out;out.label=label;out.sector=s;out.character=character;out.dimension=dimension;
  out.first=rank_lower(first,dimension,blas,exact?Sketch::none:Sketch::rows,mix64(seed+2*attempt),sparse_first,settings.oversampling*(attempt+1));
  // Any independent column set of d_q gives an injective coordinate
  // projection on ker(d_q), hence on im(d_{q+1}). No kernel basis is needed.
  vector<vector<Entry>>second;if(out.first.free.size()>budget)second=context->matrix(*higher,*middle,character,out.first.free);
  uint64_t second_nnz=0;for(auto&row:second)second_nnz+=row.size();bool sparse_second=settings.backend=="sparse"||(settings.backend=="hybrid"&&second_nnz<=uint64_t(max<uint32_t>(1,min(out.first.free.size(),higher->ids.size())))*16);
  out.second=rank_lower(second,higher->ids.size(),blas,exact?Sketch::none:Sketch::columns,mix64(seed+2*attempt+1),sparse_second,settings.oversampling*(attempt+1),uint32_t(out.first.free.size()-min<uint64_t>(budget,out.first.free.size())));
  if(uint64_t(out.first.value)+out.second.value>dimension)throw runtime_error("rank bounds violate the chain-complex dimension");
  out.upper=dimension-out.first.value-out.second.value;
  logline("ZERO_BLOCK n="+to_string(n)+" sector="+to_string(s)+" kind="+label+" trial="+to_string(attempt+1)+" C="+to_string(dimension)+" rank>="+to_string(out.first.value)+"+"+to_string(out.second.value)+" upper="+to_string(out.upper),true);
  if(out.upper<best.upper)best=move(out);if(best.upper<=budget)break;
 }
 return best;
}
inline Bound component_bound(Engine&e,int n,int k,const Settings&settings,const Blas&blas,bool exact,const map<int,uint64_t>*budgets=nullptr){
 if(e.state.chain.completed!=n-1)throw runtime_error("zero query requires the immediately preceding source checkpoint");
 VirtualBoundaryScope virtual_maps(e.state,e.automorphisms,e.field);strip_window_state=e.state.chain.window;Bound out;
 if(settings.backend=="adaptive"||(settings.backend=="hybrid"&&k<=2)){
  struct Cap{int old;bool rank_only;int64_t budget;Cap(int cap):old(resolution_degree_cap),rank_only(zero_rank_only),budget(zero_proper_budget){resolution_degree_cap=min(old,cap);zero_rank_only=true;}~Cap(){resolution_degree_cap=old;zero_rank_only=rank_only;zero_proper_budget=budget;}}cap(n-k);
  for(auto orbit:e.automorphisms.orbits(n)){auto goal=budgets?budgets->at(orbit.representative):0;zero_proper_budget=exact?-1:int64_t(goal);auto result=compute_sector(e.state.chain.gs,n,orbit.representative,k,e.field,true);if(!exact&&result.beta.at(k)<goal)throw runtime_error("adaptive bound contradicts proper-monodromy lower bound");Record record;record.label="adaptive_exact_counts";record.sector=orbit.representative;record.multiplicity=orbit.sectors.size();record.upper=result.beta.at(k);record.first.exact=record.second.exact=true;out.value+=record.upper*record.multiplicity;out.records.push_back(move(record));}return out;
 }
 for(auto orbit:e.automorphisms.orbits(n)){
  int s=orbit.representative;uint32_t generator=0;int order=1;uint64_t budget=(!exact&&budgets)?budgets->at(s):0;
  auto append=[&](shared_ptr<ReducedChainContext>context,int character,uint32_t copies,const string&label,uint64_t goal=0){auto record=complex_bound(context,n,s,k,character,label,settings,blas,exact,goal);record.multiplicity=copies*orbit.sectors.size();out.value+=record.upper*record.multiplicity;out.exact&=record.first.exact&&record.second.exact;out.records.push_back(move(record));};
  if(settings.reduced&&n%2&&reflection_chain_generator(e.automorphisms,s,generator)){
   for(int sign=0;sign<2;sign++)append(make_shared<ProductContext>(e.state,e.automorphisms,e.field,generator,4,sign?e.field.sub(0,1):1),sign,1,"reflection_eigen_"+to_string(sign));
  }else if(settings.reduced&&product_chain_symmetry(e.automorphisms,s,e.field,generator,order)){
   append(make_shared<ProductContext>(e.state,e.automorphisms,e.field,generator,order),0,1,"product_order_"+to_string(order),budget);
  }else if(settings.reduced&&group_family==GroupFamily::dihedral&&group->degree==5&&e.automorphisms.size==20&&n%2==0&&s==0){
   auto context=make_shared<TranslationContext>(e.state,e.automorphisms,e.field);append(context,0,1,"translation_trivial");append(context,1,4,"translation_nontrivial");
  }else append(make_shared<PlainContext>(e.state,e.automorphisms,e.field),0,1,"original",budget);
 }
 if(exact&&!out.exact)throw runtime_error("proper-monodromy correction must be exact");return out;
}

// Refine the Mobius correction by the actual boundary product. This supplies
// the amount of proper-monodromy homology which is allowed to remain in each
// whole-space product sector. For S_d enumerate invariant set partitions; for
// D_m enumerate the reflection subgroups. No stability assertion is involved.
inline map<int,uint64_t>proper_sector_budgets(const vector<Component>&components,const vector<unique_ptr<Engine>>&engines,const vector<Bound>&bounds,int main_index,int n,const cpp_int&expected){
 if(components.size()==1){if(expected!=0)throw runtime_error("unexpected correction without proper components");partition_blocks=components[main_index].blocks;init_words(min(engines[main_index]->options.k+2,engines[main_index]->options.n));map<int,uint64_t>out;for(auto orbit:engines[main_index]->automorphisms.orbits(n))out[orbit.representative]=0;return out;}
 if(group_family==GroupFamily::catalog){
  vector<vector<uint64_t>>dimensions(components.size());map<uint32_t,size_t>component_index;
  for(size_t i=0;i<components.size();i++){
   auto id=components[i].blocks.at(0);component_index[id]=i;if(int(i)==main_index)continue;
   partition_blocks=components[i].blocks;init_words(min(engines[i]->options.k+2,engines[i]->options.n));dimensions[i].resize(group->order);
   for(auto orbit:engines[i]->automorphisms.orbits(n)){uint64_t value=0;for(auto&r:bounds[i].records)if(r.sector==unsigned(orbit.representative)){if(r.multiplicity%orbit.sectors.size())throw runtime_error("nonintegral subgroup character multiplicity");value+=r.upper*(r.multiplicity/orbit.sectors.size());}for(auto s:orbit.sectors)dimensions[i][s]=value;}
  }
  partition_blocks=components[main_index].blocks;init_words(min(engines[main_index]->options.k+2,engines[main_index]->options.n));map<int,uint64_t>out;cpp_int total=0;
  auto&ambient=finite_instance->components[finite_instance->main_component];
  for(auto orbit:engines[main_index]->automorphisms.orbits(n)){
   auto product=ambient.members.at(orbit.representative);cpp_int correction=0;
   for(auto&h:finite_instance->subgroups)if(h.members.size()>1&&h.members.size()<finite_instance->ambient.order&&h.mobius!=0){auto local=h.to_component.at(product);if(local>=0)correction+=h.mobius*dimensions.at(component_index.at(h.component)).at(local);}
   if(correction>0)throw runtime_error("negative proper-monodromy dimension in finite product sector");auto value=(-correction).convert_to<uint64_t>();out[orbit.representative]=value;total+=cpp_int(value)*orbit.sectors.size();
  }
  if(total!=expected)throw runtime_error("finite productwise and aggregate Mobius corrections disagree");return out;
 }
 vector<vector<uint64_t>>dimensions(components.size());vector<shared_ptr<PermutationGroup>>groups(components.size());map<vector<int>,size_t>index;
 for(size_t i=0;i<components.size();i++){auto&c=components[i];index[c.blocks]=i;partition_blocks=c.blocks;init_words(min(engines[i]->options.k+2,engines[i]->options.n));groups[i]=make_shared<PermutationGroup>(*group);if(int(i)==main_index)continue;dimensions[i].resize(group->order);
  for(auto orbit:engines[i]->automorphisms.orbits(n)){uint64_t value=0;for(auto&r:bounds[i].records)if(r.sector==unsigned(orbit.representative)){if(r.multiplicity%orbit.sectors.size())throw runtime_error("nonintegral character multiplicity");value+=r.upper*(r.multiplicity/orbit.sectors.size());}for(auto s:orbit.sectors)dimensions[i][s]=value;}
 }
 partition_blocks=components[main_index].blocks;init_words(min(engines[main_index]->options.k+2,engines[main_index]->options.n));map<int,uint64_t>out;cpp_int total=0;auto orbits=engines[main_index]->automorphisms.orbits(n);int d=engines[main_index]->options.d;
 for(auto orbit:orbits){int s=orbit.representative;cpp_int correction=0;
  if(group_family==GroupFamily::dihedral){
   for(size_t i=0;i<components.size();i++)if(int(i)!=main_index){int r=components[i].blocks[0],step=d/r,rotation=s%d,mu=mobius_integer(step);if(s<d){if(rotation%step==0)correction+=cpp_int(mu)*step*dimensions[i][rotation/step];}else{int a=rotation%step;correction+=cpp_int(mu)*dimensions[i][r+(rotation-a)/step];}}
  }else{
   vector<int>permutation(d);for(int j=0;j<d;j++)permutation[j]=groups[main_index]->perms[size_t(s)*d+j];vector<vector<int>>blocks;
   auto visit=[&](auto&&self,int vertex)->void{
    if(vertex<d){auto count=blocks.size();for(size_t i=0;i<count;i++){blocks[i].push_back(vertex);self(self,vertex+1);blocks[i].pop_back();}blocks.push_back({vertex});self(self,vertex+1);blocks.pop_back();return;}
    if(blocks.size()==1)return;vector<int>which(d);for(size_t i=0;i<blocks.size();i++)for(auto v:blocks[i])which[v]=i;for(int v=0;v<d;v++)if(which[v]!=which[permutation[v]])return;
    vector<vector<int>>nontrivial;vector<int>key;for(auto&b:blocks)if(b.size()>1)nontrivial.push_back(b);sort(nontrivial.begin(),nontrivial.end(),[](auto&a,auto&b){return a.size()!=b.size()?a.size()>b.size():a<b;});for(auto&b:nontrivial)key.push_back(b.size());if(key.empty())return;auto at=index.find(key);if(at==index.end())throw runtime_error("missing Young subgroup in product correction");auto i=at->second;array<uint8_t,32>p{};int offset=0;for(auto&block:nontrivial){for(size_t j=0;j<block.size();j++){auto image=find(block.begin(),block.end(),permutation[block[j]]);if(image==block.end())throw runtime_error("product left invariant partition");p[offset+j]=offset+(image-block.begin());}offset+=block.size();}auto h=groups[i]->rank(p.data());auto mu=factorial_big(blocks.size()-1);if(blocks.size()%2==0)mu=-mu;correction+=mu*dimensions[i][h];
   };visit(visit,0);
  }
  if(correction>0)throw runtime_error("negative proper-monodromy dimension in product sector");auto value=(-correction).convert_to<uint64_t>();out[s]=value;total+=cpp_int(value)*orbit.sectors.size();
 }
 if(total!=expected)throw runtime_error("productwise and aggregate Mobius corrections disagree");return out;
}
inline uint64_t source_digest(const filesystem::path&path,const Engine&e){
 uint64_t h=e.state.chain.fingerprint;if(filesystem::exists(path)){ifstream in(path,ios::binary);in.seekg(-8,ios::end);char b[8];in.read(b,8);if(!in)throw runtime_error("cannot read source checkpoint digest");uint64_t digest=0;for(int i=7;i>=0;i--)digest=(digest<<8)|uint8_t(b[i]);h=hash_number(h,digest);}return hash_number(hash_number(h,e.state.chain.gs.size()),e.state.modules.size());
}
inline void write_rank(BinaryWriter&w,const Rank&r){for(auto x:{r.value,r.input_rows,r.input_cols,r.rows,r.cols})w.var(x);w.u64(r.seed);w.u64(r.matrix_hash);w.var(r.exact);for(auto*v:{&r.pivots,&r.pivot_rows,&r.pivot_values,&r.free}){w.var(v->size());for(auto x:*v)w.var(x);}}
inline Rank read_rank(BinaryReader&r){Rank out;out.value=r.var();out.input_rows=r.var();out.input_cols=r.var();out.rows=r.var();out.cols=r.var();out.seed=r.u64();out.matrix_hash=r.u64();out.exact=r.var();for(auto*v:{&out.pivots,&out.pivot_rows,&out.pivot_values,&out.free}){v->resize(r.var());for(auto&x:*v)x=r.var();}return out;}
inline Bound cached_bound(Engine&e,const Component&c,int n,const Settings&settings,const Blas&blas,bool exact,const map<int,uint64_t>*budgets=nullptr){
 uint64_t source=source_digest(c.path,e),config=hash_string(c.config,"zero_bound_pivots_v1|"+settings.backend+"|"+to_string(settings.reduced)+"|"+to_string(settings.seed)+"|"+to_string(settings.trials)+"|"+to_string(settings.oversampling)+"|"+to_string(exact));
 auto path=c.path.parent_path()/"zero_bounds"/("n"+to_string(n)+"_"+to_string(config)+"_"+to_string(source)+".bin");
 if(settings.cache&&filesystem::exists(path)){BinaryReader r(path);read_header(r,"zero_bound_pivots_v1",config,source,n,0,e.options.prime);Bound out;out.value=r.var();out.exact=r.var();out.records.resize(r.var());for(auto&record:out.records){record.label=r.text();record.sector=r.var();record.character=r.var();record.multiplicity=r.var();record.dimension=r.var();record.upper=r.var();record.first=read_rank(r);record.second=read_rank(r);}r.finish();if(exact&&!out.exact)throw runtime_error("cached proper bound is not exact");logline("ZERO_RESUME component="+c.tag+" n="+to_string(n),true);return out;}
 auto local=settings;local.workdir=path.parent_path()/("progress_"+to_string(config)+"_"+to_string(source));auto out=component_bound(e,n,e.options.k,local,blas,exact,budgets);BinaryWriter w(path);write_header(w,"zero_bound_pivots_v1",config,source,n,0,e.options.prime);w.var(out.value);w.var(out.exact);w.var(out.records.size());for(auto&record:out.records){w.text(record.label);w.var(record.sector);w.var(record.character);w.var(record.multiplicity);w.var(record.dimension);w.var(record.upper);write_rank(w,record.first);write_rank(w,record.second);}w.finish();return out;
}
inline string quote(const string&s){string out="\"";for(char c:s){if(c=='\"'||c=='\\')out+='\\';if(c=='\n')out+="\\n";else out+=c;}return out+'\"';}
inline void json_vector(ostream&out,const vector<uint32_t>&v){out<<'[';for(size_t i=0;i<v.size();i++){if(i)out<<',';out<<v[i];}out<<']';}
inline void json_rank(ostream&out,const Rank&r){out<<"{\"rank_lower_bound\":"<<r.value<<",\"input_rows\":"<<r.input_rows<<",\"input_columns\":"<<r.input_cols<<",\"sketch_rows\":"<<r.rows<<",\"sketch_columns\":"<<r.cols<<",\"exact_rank\":"<<(r.exact?"true":"false")<<",\"seed\":\""<<r.seed<<"\",\"matrix_digest\":\""<<r.matrix_hash<<"\",\"pivot_columns\":";json_vector(out,r.pivots);out<<",\"minor_rows_in_pivot_order\":";json_vector(out,r.pivot_rows);out<<",\"minor_pivots\":";json_vector(out,r.pivot_values);out<<'}';}
inline void json_bound(ostream&out,const Bound&b){out<<"{\"homology_upper_bound\":"<<b.value<<",\"exact\":"<<(b.exact?"true":"false")<<",\"blocks\":[";for(size_t i=0;i<b.records.size();i++){auto&r=b.records[i];if(i)out<<',';bool adaptive=r.label=="adaptive_exact_counts";out<<"{\"kind\":"<<quote(r.label)<<",\"sector\":"<<r.sector<<",\"character\":"<<r.character<<",\"multiplicity\":"<<r.multiplicity<<",\"chain_dimension\":"<<(adaptive?"null":to_string(r.dimension))<<",\"upper_bound\":"<<r.upper<<",\"method\":"<<quote(adaptive?"adaptive_exact_counts":"two_rank_bounds");if(!adaptive){out<<",\"first_boundary\":";json_rank(out,r.first);out<<",\"second_boundary\":";json_rank(out,r.second);}out<<'}';}out<<"]}";}
} // namespace zerocert
