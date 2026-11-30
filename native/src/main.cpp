#include "checkpoint.hpp"
#include "combined.hpp"
#include <charconv>

struct Options {
 int d=3,k=4,n=30,zero_tail=0,stop_degree=-1;
 uint32_t prime=2147483647;
 string space="both";
 string multigrade;
 filesystem::path directory,log_file,workbook_path,combined_directory="combined-results";
 bool full_without_main=false,keep_sectors=false,self_test=false,final_counts=false,sector_symmetry=true,combined_output=true,workbook_output=true;
 int sector_worker_limit=0;

 int sector_worker_budget() const {
  const int budget=thread_budget();
  return sector_worker_limit ? min(budget,sector_worker_limit) : budget;
 }
};
string blocks_tag(const vector<int>&blocks){string out;for(auto b:blocks){if(!out.empty())out+="x";out+=to_string(b);}return out.empty()?"empty":out;}
cpp_int factorial_big(int n){cpp_int value=1;for(int i=2;i<=n;i++)value*=i;return value;}
struct Component{vector<int>blocks;cpp_int coefficient;string tag;uint64_t config;filesystem::path path,cache;State state;bool counts_only=false;};
filesystem::path final_scalar_path(const Component&c,int n){return c.path.parent_path()/("final_n"+to_string(n)+"_src"+to_string(c.state.fingerprint)+".scalar");}
void save_final_scalar(const Component&c,const Options&o,int n,const vector<uint64_t>&beta){BinaryWriter w(final_scalar_path(c,n));write_header(w,"final_counts",c.config,c.state.fingerprint,n,0,o.prime);w.var(beta.size());for(auto x:beta)w.var(x);w.finish();}
void load_final_scalar(Component&c,const Options&o){auto path=final_scalar_path(c,o.n);if(!o.final_counts||c.state.completed+1!=o.n||!filesystem::exists(path))return;BinaryReader r(path);read_header(r,"final_counts",c.config,c.state.fingerprint,o.n,0,o.prime);if(r.var()!=unsigned(o.k+1))throw runtime_error("final count width mismatch");vector<uint64_t>beta(o.k+1);for(auto&x:beta)x=r.var();r.finish();c.state.history.push_back(move(beta));c.state.completed=o.n;c.counts_only=true;}
void integer_partitions(int remaining,int largest,vector<int>&parts,const function<void(const vector<int>&)>&visit){if(!remaining){visit(parts);return;}for(int p=min(remaining,largest);p>=1;p--){parts.push_back(p);integer_partitions(remaining-p,p,parts,visit);parts.pop_back();}}
int mobius_integer(int n){int result=1;for(int p=2;p*p<=n;p++)if(n%p==0){n/=p;result=-result;if(n%p==0)return 0;while(n%p==0)n/=p;}if(n>1)result=-result;return result;}
vector<Component>components_for(const Options&o){map<vector<int>,cpp_int>coefficients;
 if(o.space=="whole")coefficients[whole_blocks(o.d)]=1;
 else if(group_family==GroupFamily::catalog){for(uint32_t i=0;i<finite_instance->components.size();i++)if(finite_instance->components[i].coefficient)coefficients[{int(i)}]=finite_instance->components[i].coefficient;}
 else if(group_family==GroupFamily::dihedral){for(int r=1;r<=o.d;r++)if(o.d%r==0){int index=o.d/r;coefficients[{r}]=mobius_integer(index)*index;}}
 else{vector<int>parts;integer_partitions(o.d,o.d,parts,[&](const vector<int>&partition){map<int,int>multiplicities;cpp_int denominator=1;vector<int>key;
   for(auto size:partition){denominator*=factorial_big(size);multiplicities[size]++;if(size>1)key.push_back(size);}
   for(auto [size,count]:multiplicities){(void)size;denominator*=factorial_big(count);}if(key.empty())return;
   auto count=factorial_big(o.d)/denominator;auto mu=factorial_big(partition.size()-1);if(partition.size()%2==0)mu=-mu;coefficients[key]+=count*mu;});}
 if(o.full_without_main)for(auto it=coefficients.begin();it!=coefficients.end();)if(main_blocks(it->first,o.d))it=coefficients.erase(it);else ++it;
 vector<Component>out;
 for(auto&[blocks,coefficient]:coefficients){if(!coefficient)continue;Component c;c.blocks=blocks;c.coefficient=coefficient;c.tag=group_family==GroupFamily::catalog?instance_name(o.d)+"_H"+to_string(blocks.at(0)):(group_family==GroupFamily::dihedral?"D":"")+blocks_tag(blocks);auto name=(group_family==GroupFamily::catalog?"FiniteGroupV1|"+instance_name(o.d)+"|"+to_string(finite_instance->digest)+"|":string(group_family==GroupFamily::dihedral?"DihedralV1|":"SdV1|"))+c.tag+"|k"+to_string(o.k)+"|"+coefficient_tag(o.prime);c.config=hash_string(1469598103934665603ull,name);c.path=o.directory/("component_"+c.tag+"_k"+to_string(o.k)+"_"+coefficient_tag(o.prime))/("state.bin");c.cache=c.path.parent_path()/"sectors";c.state=load_state(c.path,c.config,o.k,o.prime,false);load_final_scalar(c,o);out.push_back(move(c));}
 sort(out.begin(),out.end(),[](const auto&a,const auto&b){auto size=[](auto&c){int n=0;for(auto x:c.blocks)n+=x*(x-1)/2;return n;};if(size(a)!=size(b))return size(a)<size(b);return a.blocks<b.blocks;});return out;
}

CompletedSector decode_sector(const vector<Gen>&gs,SectorResult result){CompletedSector out;out.beta=move(result.beta);out.gens.reserve(result.cycles.size());map<int,unique_ptr<Basis>>bases;
 for(auto&c:result.cycles){if(!bases.count(c.p))bases[c.p]=make_unique<Basis>(gs,c.p-1,c.w,c.s);auto&basis=*bases[c.p];Gen g{c.p,c.w,c.s,{}};g.d.reserve(c.v.size());for(auto x:c.v){auto [target,word]=basis.decode(x.col);
#ifdef HUR_PACKED31
 if(target>=(1u<<27)||word>UINT32_MAX)throw runtime_error("packed F31 differential limit; resume using hurwitz-fp --prime 31");
#endif
#ifdef HUR_FP
 g.d.push_back({target,word,x.value});
#else
 (void)target;(void)word;throw runtime_error("internal rational decoder used for a modular map");
#endif
 }vector<Entry>().swap(c.v);out.gens.push_back(move(g));}return out;
}

filesystem::path completed_path(const Component&c,int n,int s){return c.cache/("w"+to_string(n)+"_s"+to_string(s)+"_src"+to_string(c.state.fingerprint)+".done"+(c.counts_only?".counts":""));}
SectorResult compute_sector(const vector<Gen>&gs,int n,int s,int cutoff,Field f,bool counts_only=false){strip_stats={};check_resources();
#ifdef HUR_EQUIVARIANT_CONTINUATION
#endif
 return strip_sector_adaptive(gs,n,s,cutoff,f,counts_only);}
int choose_workers(const Component&c,int n,int cutoff,const vector<int>&sectors){
 uint64_t largest=1;for(auto s:sectors){int q=max(1,n-cutoff)-1;Basis b(c.state.gs,q,n,s);largest=max<uint64_t>(largest,b.size);if(q+1<n){Basis next(c.state.gs,q+1,n,s);largest=max<uint64_t>(largest,next.size);}}
 auto resident=budget_bytes(),free=resident>=memory_limit?0:memory_limit-resident;
 // A deliberately conservative estimate for sparse fill-in and cycle lifts.
 // Runtime RSS checks also cover stages whose fill exceeds this estimate.
 auto estimate=max<uint64_t>(32ull<<20,largest*4096);return max<int>(1,min<uint64_t>(min<size_t>(worker_threads,sectors.size()),max<uint64_t>(1,free/max<uint64_t>(1,estimate))));
}

// On the minimal-resolution dual, evaluate U=sum_a[a|a] using two
// consecutive one-letter differential terms. Record small matrix ranks;
// a full modular rank on exact rational maps certifies a rational isomorphism.
void record_primary_maps(const Component&c,const Options&o,int n){
 if(n<2||c.counts_only)return;
#ifdef HUR_FP
 Field f{o.prime};
#else
 Field f{2147483647};
#endif
 auto path=c.path.parent_path()/"primary.csv";bool header=!filesystem::exists(path);ofstream out(path,ios::app);
 if(header)out<<"n,homological_degree,source_dimension,target_dimension,rank_mod_prime,prime,status\n";
 for(int h=0;h<=o.k;h++){
  vector<uint32_t>source,target;vector<int32_t>local(c.state.gs.size(),-1);
  for(uint32_t j=0;j<c.state.gs.size();j++){auto&g=c.state.gs[j];if(g.w==n-2&&g.p==n-2-h){local[j]=source.size();source.push_back(j);}if(g.w==n&&g.p==n-h)target.push_back(j);}
  if(source.size()>256||target.size()>256){out<<n<<","<<h<<","<<source.size()<<","<<target.size()<<",,"<<f.p<<",rank_skipped_large\n";continue;}
  vector<vector<uint32_t>>a(target.size(),vector<uint32_t>(source.size()));
  auto coefficient=[&](const Term&t){
#ifdef HUR_FP
   return t.residue;
#else
   return f.frombig(t.value);
#endif
  };
  for(size_t row=0;row<target.size();row++)for(auto&t:c.state.gs[target[row]].d){auto&mid=c.state.gs[t.target];if(mid.w!=n-1)continue;for(auto&u:mid.d)if(local[u.target]>=0&&t.word==u.word){auto j=local[u.target];a[row][j]=f.add(a[row][j],f.mul(coefficient(t),coefficient(u)));}}
  size_t rank=0;for(size_t col=0;col<source.size()&&rank<target.size();col++){size_t pivot=rank;while(pivot<target.size()&&!a[pivot][col])pivot++;if(pivot==target.size())continue;swap(a[pivot],a[rank]);auto inv=f.inv(a[rank][col]);for(size_t j=col;j<source.size();j++)a[rank][j]=f.mul(a[rank][j],inv);for(size_t i=rank+1;i<target.size();i++)if(a[i][col]){auto value=a[i][col];for(size_t j=col;j<source.size();j++)a[i][j]=f.sub(a[i][j],f.mul(value,a[rank][j]));}rank++;}
  bool iso=rank==source.size()&&rank==target.size();
#ifdef HUR_FP
  string status=iso?"field_isomorphism":"field_not_isomorphism";
#else
  string status=iso?"rational_isomorphism_certified":source.size()!=target.size()?"not_isomorphism_dimensions":"rational_rank_lower_bound";
#endif
  out<<n<<","<<h<<","<<source.size()<<","<<target.size()<<","<<rank<<","<<f.p<<","<<status<<"\n";
 }
 if(!out)throw runtime_error("could not write primary map ranks");
}

#ifndef HUR_FP
struct RationalProgress{int last_attempt=-1;cpp_int modulus=1;vector<CrtCycle>crt;vector<uint8_t>done;vector<Gen>gens;vector<uint32_t>beta;};
void save_qprogress(const filesystem::path&path,const RationalProgress&p,uint64_t config,uint64_t source,int n,int s){BinaryWriter w(path);write_header(w,"Qprogress",config,source,n,s,0);w.var(p.last_attempt+1);w.big(p.modulus);w.var(p.beta.size());for(auto x:p.beta)w.var(x);w.var(p.crt.size());for(size_t i=0;i<p.crt.size();i++){auto&c=p.crt[i];w.var(c.p);w.var(c.w);w.var(c.s);w.var(c.free);w.var(c.v.size());for(auto&[col,value]:c.v){w.var(col);w.big(value);}w.var(p.done[i]);if(p.done[i])write_gen(w,p.gens[i]);}w.finish();}
RationalProgress load_qprogress(const filesystem::path&path,uint64_t config,uint64_t source,int n,int s){RationalProgress p;BinaryReader r(path);read_header(r,"Qprogress",config,source,n,s,0);p.last_attempt=int(r.var())-1;p.modulus=r.big();auto columns=r.var();p.beta.resize(columns);for(auto&x:p.beta)x=r.var();auto count=r.var();check_resources(count*(sizeof(CrtCycle)+sizeof(Gen)));p.crt.resize(count);p.done.resize(count);p.gens.resize(count);for(size_t i=0;i<count;i++){auto&c=p.crt[i];c.p=r.var();c.w=r.var();c.s=r.var();c.free=r.var();auto entries=r.var();check_resources(entries*sizeof(pair<uint32_t,cpp_int>));c.v.reserve(entries);for(size_t j=0;j<entries;j++){auto col=r.var();auto value=r.big();c.v.emplace_back(col,move(value));}p.done[i]=r.var();if(p.done[i])p.gens[i]=read_gen(r,false);}r.finish();return p;}
#endif

// Multigrading: the grading group must record exact per-component letter counts
// (rack files written with modulus > n). A sector's multidegree is then the letter
// count of any word reaching it; braiding and inner symmetries preserve it.
vector<int>multigrade_letter_color;int multigrade_colors=0;
void load_multigrade(const Options&o){
 if(o.multigrade.empty())return;
 if(group_family!=GroupFamily::catalog||finite_instance->ambient.file_letters.empty())throw runtime_error("--multigrade needs a rack file instance");
 if(o.final_counts)throw runtime_error("--multigrade cannot be combined with final counts");if(o.space!="whole")throw runtime_error("--multigrade needs --space whole");
 ifstream in(o.multigrade);if(!in)throw runtime_error("cannot open multigrade file "+o.multigrade);
 auto&fl=finite_instance->ambient.file_letters;vector<int>color(fl.size());
 for(auto&x:color){if(!(in>>x)||x<0||x>=64)throw runtime_error("multigrade file: one component index (0..63) per rack-file letter");multigrade_colors=max(multigrade_colors,x+1);}
 if(!finite_instance->ambient.rack_table.empty()){multigrade_letter_color=color;return;}
 map<uint32_t,int>by_element;for(size_t i=0;i<fl.size();i++)by_element[fl[i]]=color[i];
 multigrade_letter_color.clear();for(auto a:finite_instance->ambient.letters)multigrade_letter_color.push_back(by_element.at(a));
}
map<uint32_t,vector<int>>sector_multidegrees(const vector<int>&blocks,int n){
 auto&comp=finite_instance->components.at(blocks.at(0));auto&amb=finite_instance->ambient.letters;
 vector<int>color(alphabet);
 if(!finite_instance->ambient.rack_table.empty())for(int a=0;a<alphabet;a++)color[a]=multigrade_letter_color[a];
 else for(int a=0;a<alphabet;a++){auto g=comp.members[letters[a]];auto at=lower_bound(amb.begin(),amb.end(),g);if(at==amb.end()||*at!=g)throw runtime_error("multigrade: letter outside the ambient class");color[a]=multigrade_letter_color[at-amb.begin()];}
 map<uint32_t,vector<int>>layer{{0u,vector<int>(multigrade_colors,0)}};
 for(int w=1;w<=n;w++){map<uint32_t,vector<int>>next;for(auto&[g,d]:layer)for(int a=0;a<alphabet;a++){auto h=group->right_letter[size_t(g)*alphabet+a];auto e=d;e[color[a]]++;auto at=next.find(h);if(at==next.end())next.emplace(h,move(e));else if(at->second!=e)throw runtime_error("multigrade: grading group does not separate multidegrees");}layer=move(next);}
 return layer;
}
filesystem::path multigrade_path(const Component&c,int n){return filesystem::path(c.path.string()+".mg"+to_string(n));}
void save_multigrade(const Component&c,int n,const map<vector<int>,vector<uint64_t>>&graded){
 ofstream mg(multigrade_path(c,n));for(auto&[d,row]:graded){string key;for(size_t i=0;i<d.size();i++)key+=(i?"_":"")+to_string(d[i]);mg<<key;for(auto x:row)mg<<","<<x;mg<<"\n";}if(!mg)throw runtime_error("multigrade write failed");
}
void write_multigrade(const vector<Component>&components,const Options&o,const filesystem::path&output,int maximum){
 if(o.multigrade.empty())return;
 ofstream csv(output/"multigrade.csv.tmp");csv<<"n,multidegree";for(int k=0;k<=o.k;k++)csv<<",whole_b"<<k;csv<<"\n";
 for(auto&c:components){if(!main_blocks(c.blocks,o.d))continue;for(int n=1;n<=maximum;n++){ifstream in(multigrade_path(c,n));string line;while(getline(in,line))if(!line.empty())csv<<n<<","<<line<<"\n";}}
 csv.close();if(!csv)throw runtime_error("multigrade CSV write failed");filesystem::rename(output/"multigrade.csv.tmp",output/"multigrade.csv");
}

void solve_weight(Component&c,const Options&o,int n,const string&label,Clock::time_point weight_started){
 if(c.state.completed>=n)return;
 ProgressHub hub(label,n,o.n,o.sector_worker_budget(),weight_started);
 c.counts_only=o.final_counts&&n==o.n;
 if(c.state.completed!=n-1)throw runtime_error("component prefix is incomplete");
 if(!c.state.resident)c.state=load_state(c.path,c.config,o.k,o.prime,true);
 partition_blocks=c.blocks;symmetric_degree=o.d;init_words(min(o.k+2,o.n));
 if(!filesystem::exists(c.path))save_state(c.path,c.state,c.config,o.k,o.prime);
 strip_window_state=c.state.window;
#ifdef HUR_PACKED31
 if(pw[min<int>(o.k+1,pw.size()-1)]>(uint64_t(1)<<32))throw runtime_error("word length exceeds packed F31 format; use hurwitz-fp --prime 31");
#endif
 auto started=Clock::now();auto sectors=weight_sectors(n);size_t original_count=sectors.size();map<int,uint32_t>multiplicity;
 if(c.counts_only&&o.sector_symmetry){sectors.clear();for(auto [s,count]:weight_sector_orbits(n)){sectors.push_back(s);multiplicity[s]=count;}}
 else for(auto s:sectors)multiplicity[s]=1;
 hub.set_total(sectors.size());hub.set_stage("product sectors");
 if(sectors.size()!=original_count)logline("SYMMETRY n="+to_string(n)+" representatives="+to_string(sectors.size())+"/"+to_string(original_count));
 const int memory_workers=choose_workers(c,n,o.k,sectors);
 const int workers=min(memory_workers,o.sector_worker_budget());
 filesystem::create_directories(c.cache);
 logline("START component="+c.tag+" n="+to_string(n)+" k="+to_string(o.k)+" sectors="+to_string(sectors.size())+" workers="+to_string(workers));atomic<size_t>finished{0};
#ifdef HUR_FP
 parallel_for(sectors.size(),workers,[&](size_t index){int s=sectors[index];SectorActivity activity(hub,s);auto path=completed_path(c,n,s);if(filesystem::exists(path)){auto value=load_completed(path,c.config,c.state.fingerprint,n,s,o.prime,o.k);(void)value;hub.sector_saved(s,true);logline("RESUME component="+c.tag+" n="+to_string(n)+" sector="+to_string(s));}
  else{auto stage=Clock::now();auto modular=compute_sector(c.state.gs,n,s,o.k,Field{o.prime},c.counts_only);auto result=decode_sector(c.state.gs,move(modular));progress_phase("checkpoint writing");save_completed(path,result,c.config,c.state.fingerprint,n,s,o.prime);hub.sector_saved(s);logline("SECTOR component="+c.tag+" n="+to_string(n)+" sector="+to_string(s)+" completed="+to_string(finished.fetch_add(1)+1)+"/"+to_string(sectors.size())+" seconds="+to_string(elapsed(stage)));}});
#else
 vector<uint8_t>complete(sectors.size());auto pp=primes();vector<uint64_t>profile_restarts(sectors.size());
 auto verifier_budget=make_shared<VerificationCacheBudget>(memory_limit/8);
 vector<unique_ptr<CertificationContext>>verification(sectors.size());
 for(size_t attempt=0;attempt<pp.size();attempt++){
  vector<size_t>remaining;for(size_t i=0;i<sectors.size();i++){if(complete[i])continue;if(filesystem::exists(completed_path(c,n,sectors[i]))){auto saved=load_completed(completed_path(c,n,sectors[i]),c.config,c.state.fingerprint,n,sectors[i],0,o.k);(void)saved;complete[i]=1;hub.sector_saved(sectors[i],true);}else remaining.push_back(i);}if(remaining.empty())break;
  // Prime passes stay sequential: modular solves share mutable Term::residue.
  // Both parallel_for calls join completely before the next residue update.
  Field f{pp[attempt]};parallel_for(c.state.gs.size(),memory_workers,[&](size_t i){for(auto&t:c.state.gs[i].d)t.residue=f.frombig(t.value);});
  parallel_for(remaining.size(),workers,[&](size_t ri){size_t i=remaining[ri];int s=sectors[i];SectorActivity activity(hub,s);auto path=completed_path(c,n,s);auto progress_path=filesystem::path(path.string()+".Qprogress");RationalProgress progress;
   if(filesystem::exists(progress_path))progress=load_qprogress(progress_path,c.config,c.state.fingerprint,n,s);
   if(progress.last_attempt>=int(attempt))return;
   progress_rational(f.p,attempt+1,progress.last_attempt<0?0:progress.modulus.bit_index()+1,count(progress.done.begin(),progress.done.end(),1),progress.crt.size(),profile_restarts[i]);
   auto mod_path=filesystem::path(path.string()+".mod"+to_string(f.p));SectorResult modular;
   if(filesystem::exists(mod_path)){BinaryReader r(mod_path);read_header(r,"modular",c.config,c.state.fingerprint,n,s,f.p);modular=read_mod_result(r,o.k);r.finish();}
   else{modular=compute_sector(c.state.gs,n,s,o.k,f);BinaryWriter w(mod_path);write_header(w,"modular",c.config,c.state.fingerprint,n,s,f.p);write_mod_result(w,modular);w.finish();}
   vector<SectorResult>one;one.push_back(move(modular));if(progress.last_attempt<0){progress.beta=one[0].beta;progress.crt=initial_crt(one);progress.modulus=f.p;}
   else{if(!merge_crt(progress.crt,progress.modulus,one,f,&progress.done)){profile_restarts[i]++;progress=RationalProgress{};progress.beta=one[0].beta;progress.crt=initial_crt(one);progress.modulus=f.p;logline("RESTART reference profile component="+c.tag+" n="+to_string(n)+" sector="+to_string(s)+" prime="+to_string(f.p),true);}else progress.modulus*=f.p;}
   progress_rational(f.p,attempt+1,progress.modulus.bit_index()+1,count(progress.done.begin(),progress.done.end(),1),progress.crt.size(),profile_restarts[i]);
   if(!verification[i])verification[i]=make_unique<CertificationContext>(c.state.gs,verifier_budget);
   int check_workers=remaining.size()==1?min(worker_threads,rational_check_workers?rational_check_workers:worker_threads):1;
   one.clear();one.shrink_to_fit();bool certified=certify_reconstruction(c.state.gs,progress.crt,progress.modulus,progress.done,progress.gens,verification[i].get(),check_workers);progress.last_attempt=attempt;
   logline("Q_PASS component="+c.tag+" n="+to_string(n)+" sector="+to_string(s)+" prime="+to_string(f.p)+" pass="+to_string(attempt+1)+" bits="+to_string(progress.modulus.bit_index()+1)+" certified="+to_string(count(progress.done.begin(),progress.done.end(),1))+"/"+to_string(progress.crt.size())+" restarts_this_run="+to_string(profile_restarts[i]),true);
   if(certified||!rational_reuse_verifier_cache)verification[i].reset();
   if(certified){CompletedSector result{move(progress.beta),move(progress.gens)};if(c.counts_only&&!o.keep_sectors)vector<Gen>().swap(result.gens);progress_phase("checkpoint writing");save_completed(path,result,c.config,c.state.fingerprint,n,s,0);complete[i]=1;hub.sector_saved(s);logline("CERTIFIED component="+c.tag+" n="+to_string(n)+" sector="+to_string(s)+" completed="+to_string(finished.fetch_add(1)+1)+"/"+to_string(sectors.size()));}
   else{save_qprogress(progress_path,progress,c.config,c.state.fingerprint,n,s);logline("Q PRECISION component="+c.tag+" n="+to_string(n)+" sector="+to_string(s)+" bits="+to_string(progress.modulus.bit_index()+1));}
  });
 }
 for(auto s:sectors)if(!filesystem::exists(completed_path(c,n,s)))throw runtime_error("rational reconstruction prime budget exhausted; completed sectors and partial reconstructions are checkpointed");
#endif
 hub.set_stage("assembling component checkpoint");SectorActivity assembly(hub,-1);progress_phase("assembly sectors",sectors.size());
 vector<uint64_t>beta(o.k+1);uint64_t added=0,terms=0,next_fingerprint=hash_number(c.state.fingerprint,n);auto old_source=c.state.fingerprint;
 auto assembling=Clock::now();size_t assembled=0;
 map<uint32_t,vector<int>>degrees;map<vector<int>,vector<uint64_t>>graded;const bool multigraded=!o.multigrade.empty()&&main_blocks(c.blocks,o.d);if(multigraded)degrees=sector_multidegrees(c.blocks,n);
 for(auto s:sectors){auto result=load_completed(completed_path(c,n,s),c.config,old_source,n,s,o.prime,o.k);for(int k=0;k<=o.k;k++)beta[k]+=uint64_t(multiplicity[s])*result.beta[k];if(multigraded){set<uint32_t>orbit{uint32_t(s)};if(multiplicity[s]>1)for(auto&a:finite_instance->components[c.blocks.at(0)].sector_automorphisms)orbit.insert(a[s]);for(auto t:orbit){auto&row=graded[degrees.at(t)];row.resize(o.k+1);for(int k=0;k<=o.k;k++)row[k]+=result.beta[k];}}if(!c.counts_only)for(auto&g:result.gens){added++;terms+=g.d.size();next_fingerprint=hash_number(next_fingerprint,g.p);next_fingerprint=hash_number(next_fingerprint,g.s);for(auto&t:g.d){next_fingerprint=hash_number(next_fingerprint,t.target);next_fingerprint=hash_number(next_fingerprint,t.word);
#ifdef HUR_FP
 next_fingerprint=hash_number(next_fingerprint,t.residue);
#else
 next_fingerprint=hash_string(next_fingerprint,t.value.str());
#endif
 }if(c.state.gs.size()>=UINT32_MAX)throw runtime_error("generator index exceeds 32 bits");c.state.gs.push_back(move(g));}assembled++;progress_count(assembled);if(elapsed(assembling)>progress_interval){check_resources();logline("ASSEMBLE component="+c.tag+" n="+to_string(n)+" sectors="+to_string(assembled)+"/"+to_string(sectors.size())+" terms="+to_string(terms));assembling=Clock::now();}}
 if(multigraded)save_multigrade(c,n,graded);
 if(c.counts_only){save_final_scalar(c,o,n,beta);c.state.history.push_back(beta);c.state.completed=n;logline("FINAL COUNTS saved; continuation maps remain checkpointed through n="+to_string(n-1));}
 else{c.state.history.push_back(beta);c.state.completed=n;c.state.fingerprint=next_fingerprint;record_primary_maps(c,o,n);trim_strip_window(c.state.gs,n,o.k);c.state.window=strip_window_state;progress_phase("state checkpoint generators",c.state.gs.size());save_state(c.path,c.state,c.config,o.k,o.prime);}
 if(!o.keep_sectors){
  // Collect first: mutating a directory during iteration can skip entries on
  // some filesystems. Only discard caches covered by the committed state.
  vector<filesystem::path>obsolete;auto prefix="w"+to_string(n)+"_";
  for(auto&entry:filesystem::directory_iterator(c.cache)){auto name=entry.path().filename().string();if(name.rfind(prefix,0)==0&&(!c.counts_only||name.find(".counts")!=string::npos))obsolete.push_back(entry.path());}
  for(auto&path:obsolete)filesystem::remove(path);
 }
 string sequence="[";for(int k=0;k<=o.k;k++){if(k)sequence+=",";sequence+=to_string(beta[k]);}sequence+="]";
 logline("WEIGHT component="+c.tag+" n="+to_string(n)+" betti="+sequence+" new_generators="+to_string(added)+" new_terms="+to_string(terms)+" seconds="+to_string(elapsed(started))+" checkpoint="+c.path.string());
}

struct ReportRow{int n;vector<cpp_int>whole,full;};
vector<ReportRow>collect_rows(const vector<Component>&components,const Options&o,int maximum){vector<ReportRow>out;for(int n=1;n<=maximum;n++){ReportRow row;row.n=n;row.whole.assign(o.k+1,0);row.full.assign(o.k+1,0);for(auto&c:components){if(c.state.history.size()<unsigned(n))throw runtime_error("missing component history");for(int k=0;k<=o.k;k++){cpp_int x=c.state.history[n-1][k];if(main_blocks(c.blocks,o.d))row.whole[k]=x;row.full[k]+=c.coefficient*x;}}if(!o.full_without_main)for(auto x:row.full)if(x<0)throw runtime_error("negative full-monodromy dimension; checkpoint or implementation inconsistency");out.push_back(move(row));}return out;}
string sequence_string(const vector<cpp_int>&v){string text="[";for(size_t i=0;i<v.size();i++){if(i)text+=",";text+=v[i].str();}return text+"]";}
void write_report(const vector<ReportRow>&rows,const Options&o,const filesystem::path&output){filesystem::create_directories(output);auto temporary=output/"betti.csv.tmp";ofstream csv(temporary);csv<<"n,coefficient_field";if(o.space!="full")for(int k=0;k<=o.k;k++)csv<<",whole_b"<<k;if(o.space!="whole")for(int k=0;k<=o.k;k++)csv<<",full_b"<<k;csv<<",rational_status\n";
 for(auto&row:rows){csv<<row.n<<","<<coefficient_tag(o.prime);if(o.space!="full")for(auto x:row.whole)csv<<","<<x;if(o.space!="whole")for(auto x:row.full)csv<<","<<x;
#ifdef HUR_FP
 csv<<",finite_field_upper_bounds\n";
#else
 csv<<",rationally_certified\n";
#endif
 }csv.close();if(!csv)throw runtime_error("CSV write failed");filesystem::rename(temporary,output/"betti.csv");
 ofstream sequences(output/"sequences.txt");for(string space:{"whole","full"}){if((o.space=="whole"&&space=="full")||(o.space=="full"&&space=="whole"))continue;sequences<<space<<"; "<<coefficient_tag(o.prime)<<"; n=1,...,"<<rows.size()<<"\n";for(int k=0;k<=o.k;k++){sequences<<"b"<<k<<": (";for(size_t i=0;i<rows.size();i++){if(i)sequences<<",";sequences<<(space=="whole"?rows[i].whole[k]:rows[i].full[k]);}sequences<<")\n";}}
}
// Publish only committed rows, including a resumed run's already-computed prefix.
void update_combined(const vector<ReportRow>&rows,const Options&o,const filesystem::path&output,bool last_only=false){
 if(!o.combined_output||rows.empty())return;
 vector<combined::Record>records;size_t first=last_only?rows.size()-1:0;
 string source=(output/"betti.csv").string();
 for(size_t i=first;i<rows.size();i++)for(int h=0;h<=o.k;h++){
  if(o.space!="full")records.push_back({rows[i].n,h,0,o.prime,rows[i].whole[h],o.k,source});
  if(o.space!="whole")records.push_back({rows[i].n,h,1,o.prime,rows[i].full[h],o.k,source});
 }
 string group=instance_name(o.d);
 auto saved=combined::merge(o.combined_directory,group,records);
 logline("COMBINED group="+group+" through_n="+to_string(rows.back().n)+" new_records="+to_string(saved.added)+" whole_csv="+saved.whole.string()+" full_csv="+saved.full.string(),true);
}
void append_report(const ReportRow&row,const Options&o,const filesystem::path&output){ofstream json(output/"progress.jsonl",ios::app);json<<"{\"group\":\""<<(group_family==GroupFamily::catalog?"finite":group_family==GroupFamily::dihedral?"dihedral":"symmetric")<<"\",\"d\":"<<o.d<<",\"n\":"<<row.n<<",\"kmax\":"<<o.k<<",\"field\":\""<<coefficient_tag(o.prime)<<"\",\"whole\":"<<sequence_string(row.whole)<<",\"full\":"<<(o.space=="whole"?string("null"):sequence_string(row.full))<<",\"rationally_certified\":";
#ifdef HUR_FP
 json<<"false";
#else
 json<<"true";
#endif
 json<<",\"elapsed_seconds\":"<<elapsed(program_started)<<",\"peak_MiB\":"<<peak_bytes()/1048576.<<"}\n";}

Options parse_options(int argc,char**argv){Options o;string family,instance;bool d_seen=false,m_seen=false;
#if defined(HUR_PACKED31) || defined(HUR_DEFAULT31)
 o.prime=31;
#endif
 for(int i=1;i<argc;i++){string key=argv[i];auto value=[&](){if(i+1>=argc)throw runtime_error("missing value for "+key);return string(argv[++i]);};
  if(key=="--instance"){instance=value();continue;}
  if(key=="--list-instances"){for(int d=3;d<=7;d++)cout<<"S"<<d<<'\n';for(int m:{5,7,9,11,13,25})cout<<"D"<<m<<'\n';for(auto&name:finite_groups::names())cout<<name<<'\n';exit(0);}
  if(key=="--sector-workers"){
   const auto argument=value();
   const auto end=argument.data()+argument.size();
   const auto parsed=std::from_chars(argument.data(),end,o.sector_worker_limit);
   if(parsed.ec!=std::errc{}||parsed.ptr!=end||o.sector_worker_limit<1)
    throw runtime_error("--sector-workers requires a positive integer");
   continue;
  }
  if(key=="--column-order"||key=="--row-order"){auto method=value();if(method!="natural"&&method!="sparse")throw runtime_error(key+" requires natural or sparse");if(key=="--column-order")sparse_column_order=method=="sparse";else sparse_row_order=method=="sparse";continue;}
  if(key=="--matrix-method"){matrix_method=value();if(matrix_method!="auto"&&matrix_method!="columns"&&matrix_method!="rows"&&matrix_method!="reference"&&matrix_method!="checked")throw runtime_error("--matrix-method requires auto, columns, rows, reference, or checked");continue;}
#ifndef HUR_FP
  if(key=="--q-filter"){auto mode=value();if(mode!="on"&&mode!="off")throw runtime_error("--q-filter requires on or off");rational_rejection_filter=mode=="on";continue;}
  if(key=="--q-cache-passes"){auto mode=value();if(mode!="on"&&mode!="off")throw runtime_error("--q-cache-passes requires on or off");rational_reuse_verifier_cache=mode=="on";continue;}
  if(key=="--q-exact-cache"){auto mode=value();if(mode!="small"&&mode!="big")throw runtime_error("--q-exact-cache requires small or big");rational_big_column_cache=mode=="big";continue;}
  if(key=="--q-check-workers"){rational_check_workers=stoi(value());if(rational_check_workers<0)throw runtime_error("--q-check-workers must be nonnegative (0 is automatic)");continue;}
  if(key=="--q-cache-mb"){double m=stod(value());if(!isfinite(m)||m<0||m>1e6)throw runtime_error("invalid rational verifier cache budget");rational_verifier_cache=uint64_t(m*1048576.);continue;}
#endif
  if(key=="--multigrade")o.multigrade=value();else if(key=="--group")family=value();else if(key=="--d"){o.d=stoi(value());d_seen=true;}else if(key=="--m"){o.d=stoi(value());m_seen=true;}else if(key=="--progress")progress_mode=value();else if(key=="--log-file")o.log_file=value();else if(key=="--combined-dir")o.combined_directory=value();else if(key=="--no-combined")o.combined_output=false;else if(key=="--xlsx"||key=="--workbook"){o.workbook_path=value();o.workbook_output=true;}else if(key=="--no-xlsx")o.workbook_output=false;else if(key=="--no-sector-symmetry")o.sector_symmetry=false;else if(key=="--full-without-main")o.full_without_main=true;else if(key=="--k"||key=="--kmax")o.k=stoi(value());else if(key=="--n"||key=="--nmax")o.n=stoi(value());else if(key=="--prime"){auto p=stoull(value());if(p>2147483647)throw runtime_error("prime exceeds supported 31-bit field range");o.prime=p;}else if(key=="--max-primes")reconstruction_primes=stoi(value());else if(key=="--space")o.space=value();else if(key=="--threads"||key=="--workers")worker_threads=stoi(value());else if(key=="--memory-gb"){double g=stod(value());if(!isfinite(g)||g<=0||g>1e6)throw runtime_error("invalid memory budget");memory_limit=uint64_t(g*1073741824.);}else if(key=="--word-cache-mb"){double m=stod(value());if(!isfinite(m)||m<0||m>1e9)throw runtime_error("invalid word-cache budget");word_cache_limit=uint64_t(m*1048576.);}else if(key=="--sector-checkpoint-seconds"){sector_checkpoint_seconds=stod(value());if(!isfinite(sector_checkpoint_seconds)||sector_checkpoint_seconds<0)throw runtime_error("--sector-checkpoint-seconds requires a nonnegative interval");}else if(key=="--pivot-limit"){auto cap=value();if(cap=="auto"||cap=="0")pivot_entry_limit=0;else{if(cap.empty()||cap.find_first_not_of("0123456789")!=string::npos)throw runtime_error("--pivot-limit requires auto or a nonnegative integer");pivot_entry_limit=stoull(cap);}}else if(key=="--progress-seconds")progress_interval=stod(value());else if(key=="--checkpoint-dir"){o.directory=value();if(o.directory.empty())throw runtime_error("--checkpoint-dir must not be empty");}else if(key=="--keep-sectors")o.keep_sectors=true;else if(key=="--final-counts-only")o.final_counts=true;else if(key=="--zero-tail")o.zero_tail=stoi(value());else if(key=="--stop-degree")o.stop_degree=stoi(value());else if(key=="--self-test")o.self_test=true;else if(key=="--help"||key=="-h"){
   cout<<"Hurwitz Betti numbers for named finite-group conjugacy classes.\n"
       <<"  --instance NAME           workbook group/class name; --list-instances\n  --group symmetric --d D  or --group dihedral --m M\n  --k K --n N               maximum homology degree and weight\n"
       <<"  --space whole|full|both    default both; framed, no fixed product\n"
       <<"  --full-without-main        with --space full: leave out the whole-rack term (full = whole + reported)\n"
       <<"  --multigrade FILE         rack-file letters' components (one per letter, file order); writes multigrade.csv\n"
       <<"  --threads T / --workers T  shared sector/internal compute budget (default 6)\n"
       <<"  --sector-workers S        maximum concurrent sectors (default shared budget)\n"
       <<"  --memory-gb G             memory budget in GiB (default 12; max RSS/footprint on Mac)\n"
       <<"  --checkpoint-dir PATH     default runs/GROUP_FIELD_kK; rerun to resume\n"
       <<"  --sector-checkpoint-seconds S initial-boundary snapshots (default 300; 0 disables)\n"
       <<"  --combined-dir PATH       shared group-wide CSV directory (default combined-results)\n"
       <<"  --no-combined             disable shared CSV and workbook updates\n"
       <<"  --xlsx PATH               shared workbook (default combined-results/Hurwitz_homology.xlsx)\n"
       <<"  --no-xlsx                 retain CSVs without writing the workbook\n"
       <<"  --matrix-method METHOD   columns (default), rows, auto, reference, or checked\n"
       <<"  --column-order METHOD    natural (default) or sparse\n"
       <<"  --row-order METHOD       natural (default) or sparse\n"
       <<"  --prime P                 field executable only; F31 executable requires 31\n"
       <<"  --max-primes P             rational reconstruction budget (default 32)\n"
#ifndef HUR_FP
       <<"  --q-filter on|off          exact-boundary rejection filter (default on)\n"
       <<"  --q-exact-cache small|big  cached exact coefficient sizes (default small)\n"
       <<"  --q-cache-passes on|off    retain verification caches between primes (default on)\n"
       <<"  --q-cache-mb M             per-sector exact-column payload cap (default 512)\n"
       <<"  --q-check-workers T        check workers when one sector remains (default 0: auto)\n"
#endif
       <<"  --word-cache-mb M          dense index budget (default 128; 0 forces DP)\n"
       <<"  --pivot-limit auto|ENTRIES optional entry cap; auto/0 uses the memory budget (default auto)\n"
       <<"  --progress-seconds S       heartbeat interval (default 10)\n  --progress compact|verbose|quiet\n  --log-file PATH            append full diagnostics\n  --no-sector-symmetry       disable endpoint orbit reduction\n"
       <<"  --zero-tail L              stop after L zeros in --stop-degree (default K)\n"
       <<"  --keep-sectors             retain sector caches after weight checkpoints\n"
       <<"  --final-counts-only        omit continuation maps at the last n; retain prefix\n"
       <<"  --self-test                check group, word indexing and shuffle algebra\n"
       <<"Positive field counts are rational upper bounds. A finite zero tail is not\n"
       <<"a proof of permanent vanishing. Full-monodromy subtraction works at every prime.\n";exit(0);
  }else throw runtime_error("unknown option "+key);
 }
 if(instance.empty()&&!family.empty()&&family!="symmetric"&&family!="dihedral"){instance=family;family.clear();}
 if(!instance.empty()){
  if(!family.empty()||d_seen||m_seen)throw runtime_error("use --instance NAME without --group/--d/--m");
  smatch match;if(regex_match(instance,match,regex("([SD])([0-9]+)"))){family=match[1]=="D"?"dihedral":"symmetric";o.d=stoi(match[2]);}
  else family="catalog";
 }
 if(family.empty())family=m_seen?"dihedral":"symmetric";
 if(family!="dihedral"&&family!="symmetric"&&family!="catalog")throw runtime_error("unknown group; use --list-instances");
 if((d_seen&&m_seen)||(family=="dihedral"&&d_seen)||(family=="symmetric"&&m_seen))throw runtime_error("use --d with symmetric groups and --m with dihedral groups");
 group_family=family=="catalog"?GroupFamily::catalog:family=="dihedral"?GroupFamily::dihedral:GroupFamily::symmetric;
 if(progress_mode!="compact"&&progress_mode!="verbose"&&progress_mode!="quiet")throw runtime_error("--progress must be compact, verbose or quiet");
 if(o.d<2||(group_family==GroupFamily::dihedral&&o.d>1000)||o.k<0||o.k>30||o.n<1||worker_threads<1||reconstruction_primes<1||reconstruction_primes>8192||memory_limit<(128ull<<20)||!isfinite(progress_interval)||progress_interval<=0)throw runtime_error("invalid parameters; require d>=2 or 2<=m<=1000, 0<=k<=30, n>=1, positive thread/memory/progress settings, and 1<=max-primes<=8192");
 if(o.space!="whole"&&o.space!="full"&&o.space!="both")throw runtime_error("--space must be whole, full or both");
 if(o.full_without_main&&o.space!="full")throw runtime_error("--full-without-main needs --space full");
#ifdef HUR_FP
 if(o.prime>2147483647u||!is_prime(o.prime))throw runtime_error("prime must be prime and <=2147483647");
#ifdef HUR_PACKED31
 if(o.prime!=31)throw runtime_error("hurwitz-fp31 requires --prime 31");
#endif
#else
 o.prime=0;
#endif
 finite_groups::finite_main_only=o.space=="whole";
 if(group_family==GroupFamily::catalog){finite_instance=make_shared<finite_groups::Instance>(instance);o.d=finite_instance->ambient.parameter;logline("INSTANCE "+instance+" order="+to_string(finite_instance->ambient.order)+" class_size="+to_string(finite_instance->ambient.letters.size())+" subgroup_components="+to_string(finite_instance->components.size()),true);}
 load_multigrade(o);
 if(o.stop_degree<0)o.stop_degree=o.k;if(o.stop_degree>o.k||o.zero_tail<0)throw runtime_error("invalid zero-tail settings");
 if(o.directory.empty()){
  string name=instance_name(o.d)+"_"+(o.prime?"F"+to_string(o.prime):string("Q"))+"_k"+to_string(o.k);
  o.directory=filesystem::path("runs")/name;
 }
 o.directory=filesystem::absolute(o.directory);o.combined_directory=filesystem::absolute(o.combined_directory);workbook_output::configure(argv[0],o.combined_directory,o.workbook_path,o.workbook_output&&o.combined_output&&!o.self_test);setenv("HUR_SPARSE_BITMAP","1",0);return o;
}

void self_test(){
 if(group_family==GroupFamily::catalog){
  partition_blocks=whole_blocks(0);auto old=word_cache_limit;
  for(auto budget:{old,uint64_t(0)}){word_cache_limit=budget;init_words(3);for(uint32_t g=0;g<group->order;g++)if(group_mul[g][group_inv[g]]||group_mul[group_inv[g]][g])throw runtime_error("finite inverse check failed");for(int a=0;a<alphabet;a++)for(int b=0;b<alphabet;b++)if(group_mul[letters[a]][letters[b]]!=group_mul[letters[b]][letters[rack[b][a]]])throw runtime_error("finite rack/product convention failed");for(int n=0;n<=3;n++)for(uint64_t w=0;w<pw[n];w++)if(sector_word(n,boundary[n][w],word_index[n][w])!=w)throw runtime_error("finite word rank/unrank failed");}
  word_cache_limit=old;cout<<"SELF TEST passed: "<<instance_name(0)<<" group, class and dense/DP word indexing\n";return;
 }
 for(auto blocks:(group_family==GroupFamily::dihedral?vector<vector<int>>{{1},{2},{3},{4},{5},{9}}:vector<vector<int>>{{2},{2,2},{3},{4},{5},{6}})){partition_blocks=blocks;init_words(4);for(uint32_t g=0;g<group->order;g++){if(group_mul[g][group_inv[g]]!=0)throw runtime_error("inverse check failed");for(int a=0;a<alphabet;a++)if(group_mul[group_mul[letters[a]][g]][letters[a]]!=group_mul[letters[a]][group_mul[g][letters[a]]])throw runtime_error("group associativity check failed");}for(int a=0;a<alphabet;a++)for(int b=0;b<alphabet;b++)if(group_mul[group_mul[letters[b]][letters[a]]][letters[b]]!=letters[rack[b][a]])throw runtime_error("rack conjugation check failed");for(int n=0;n<=4;n++)for(uint64_t w=0;w<pw[n];w++){auto g=boundary[n][w];auto i=word_index[n][w];if(sector_word(n,g,i)!=w)throw runtime_error("word rank/unrank self-test failed");}logline("SELF TEST word indexing passed for "+blocks_tag(blocks));}
 partition_blocks={3};word_cache_limit=0;init_words(5);for(int n=0;n<=5;n++)for(uint64_t w=0;w<pw[n];w++)if(sector_word(n,boundary[n][w],word_index[n][w])!=w)throw runtime_error("DP-only word indexing failed");
 Shuffle sh;using Poly=map<uint64_t,int64_t>;auto nested=[&](uint64_t a,int r,uint64_t b,int s,uint64_t c,int t,bool left){Poly out;if(left)for(auto x:*sh.get(a,r,b,s))for(auto y:*sh.get(x.word,r+s,c,t))out[y.word]+=int64_t(x.value)*y.value;else for(auto x:*sh.get(b,s,c,t))for(auto y:*sh.get(a,r,x.word,s+t))out[y.word]+=int64_t(x.value)*y.value;for(auto i=out.begin();i!=out.end();)if(!i->second)i=out.erase(i);else ++i;return out;};
 for(int r=0;r<=4;r++)for(int s=0;r+s<=4;s++)for(int t=0;r+s+t<=4;t++)for(uint64_t a=0;a<pw[r];a++)for(uint64_t b=0;b<pw[s];b++)for(uint64_t c=0;c<pw[t];c++)if(nested(a,r,b,s,c,t,true)!=nested(a,r,b,s,c,t,false))throw runtime_error("shuffle associativity failed");logline("SELF TEST DP and shuffle associativity passed");}

int main(int argc,char**argv){try{auto options=parse_options(argc,argv);open_diagnostic_log(options.log_file);signal(SIGINT,[](int){interrupted=1;});signal(SIGTERM,[](int){interrupted=1;});if(options.self_test){self_test();logline("SELF TEST passed",true);return 0;}
 // Legacy experimental environment settings are excluded from this CLI.
 unsetenv("HUR_COLUMN_ORDER");unsetenv("HUR_HENSEL");unsetenv("HUR_REORDER");
 RunLock lock(options.directory/"run.lock");auto components=components_for(options);int common=components.empty()?0:options.n;for(auto&c:components)common=min(common,c.state.completed);auto output=options.directory/(string("results_")+instance_name(options.d)+"_k"+to_string(options.k)+"_"+coefficient_tag(options.prime)+"_"+options.space);filesystem::create_directories(output);
 auto rows=collect_rows(components,options,common);write_report(rows,options,output);write_multigrade(components,options,output,common);update_combined(rows,options,output);int zeros=0;bool positive=false;for(auto&row:rows){auto&v=options.space=="whole"?row.whole:row.full;if(v[options.stop_degree]){positive=true;zeros=0;}else if(positive)zeros++;}
 ostringstream memory_setting;memory_setting<<fixed<<setprecision(1)<<memory_limit/1073741824.;
 logline(string("RUN group=")+instance_name(options.d)+" k="+to_string(options.k)+" target_n="+to_string(options.n)+" mode="+coefficient_tag(options.prime)+" components="+to_string(components.size())+" completed_through="+to_string(common)+" max_threads="+to_string(worker_threads)+" compute_budget="+to_string(thread_budget())+" sector_limit="+to_string(options.sector_worker_budget())+" internal_limit="+to_string(internal_workers())+" hardware_logical="+to_string(thread::hardware_concurrency())+" memory_budget_GiB="+memory_setting.str()+" checkpoint_dir="+options.directory.string());
 for(int n=common+1;n<=options.n;n++){
  if(options.zero_tail&&zeros>=options.zero_tail){logline("STOP verified zero stretch; this is not an all-n stability certificate");break;}
  auto weight_started=Clock::now();logline("N_BEGIN n="+to_string(n)+"/"+to_string(options.n)+" completed_weights="+to_string(n-1)+"/"+to_string(options.n));
  for(size_t ci=0;ci<components.size();ci++){auto&component=components[ci];if(component.state.completed>=n)continue;solve_weight(component,options,n,component.tag+" ["+to_string(ci+1)+"/"+to_string(components.size())+"]",weight_started);if(components.size()>1){vector<Gen>().swap(component.state.gs);component.state.resident=false;}}
  rows=collect_rows(components,options,n);write_report(rows,options,output);write_multigrade(components,options,output,n);append_report(rows.back(),options,output);auto&last=rows.back();string message="RESULT n="+to_string(n)+"/"+to_string(options.n)+" weight_elapsed="+seconds_text(elapsed(weight_started))+" field="+coefficient_tag(options.prime);if(options.space!="full")message+=" whole="+sequence_string(last.whole);if(options.space!="whole")message+=" full="+sequence_string(last.full);logline(message);update_combined(rows,options,output,true);
  auto&v=options.space=="whole"?last.whole:last.full;if(v[options.stop_degree]){positive=true;zeros=0;}else if(positive)zeros++;
 }
 logline("SAVED "+(output/"betti.csv").string()+" and sequences.txt");
 if(options.combined_output){
  string group=instance_name(options.d);
  logline("SAVED combined CSVs "+(options.combined_directory/(group+"_whole.csv")).string()+" and "+(options.combined_directory/(group+"_full.csv")).string());
 }
#ifdef HUR_FP
 logline("Positive counts are finite-field upper bounds for rational Betti numbers; zero counts certify rational vanishing.");
#else
 logline("All reported counts are certified rational Betti numbers.");
#endif
 return 0;
 }catch(const bad_alloc&){cerr<<"ERROR: allocation failed; completed checkpoints are retained. Reduce --threads or --k.\n";return 2;}
 catch(const exception&e){cerr<<"ERROR: "<<e.what()<<"\n";return interrupted?130:1;}}
