#include "../equivariant/continuation.hpp"
#include "rank31.hpp"
#include "certificate.hpp"

using namespace equivariant;
using namespace zerocert;

void publish_zero(const Options&o,const string&group,int n,const filesystem::path&certificate,bool whole_zero){
 if(!o.combined_output)return;vector<combined::Record>rows;rows.push_back({n,o.k,1,0,cpp_int(0),o.k,certificate.string()});if(whole_zero)rows.push_back({n,o.k,0,0,cpp_int(0),o.k,certificate.string()});combined::merge(o.combined_directory,group,rows);
}

// Values in committed histories cost no further algebra. Omitted capped
// degrees remain absent; a randomized upper bound is never labeled exact.
struct FieldValue{int n,k,space;cpp_int value;bool exact;};
void publish_field_values(const Options&o,const string&name,const vector<Component>&components,const vector<unique_ptr<Engine>>&engines,int main_index,int print_n=0,const vector<FieldValue>&terminal={}){
 vector<FieldValue>values;int common=o.n;for(auto&e:engines)common=min(common,e->state.chain.completed);
 for(int n=1;n<=common;n++)for(int k=0;k<=o.k;k++){
  auto whole=engines[main_index]->state.chain.history.at(n-1).at(k);bool known=true;cpp_int full=0;
  for(size_t i=0;i<components.size();i++){auto v=engines[i]->state.chain.history.at(n-1).at(k);if(v==UINT64_MAX){known=false;break;}full+=components[i].coefficient*v;}
  if(whole!=UINT64_MAX&&o.space!="full")values.push_back({n,k,0,cpp_int(whole),true});
  if(known&&o.space!="whole"){if(full<0)throw runtime_error("negative full field Betti number");values.push_back({n,k,1,full,true});}
 }
 values.insert(values.end(),terminal.begin(),terminal.end());filesystem::create_directories(o.directory);auto path=o.directory/"finite_field_values.csv",temp=filesystem::path(path.string()+".tmp");ofstream out(temp);out<<"group,field,space,n,k,value,status\n";
 // The ledger stores exact Fp dimensions. Transient positive rank bounds
 // remain in the status CSV until exact continuation commits that weight.
 vector<combined::Record>records;for(auto&v:values){out<<name<<",F"<<o.prime<<","<<(v.space?"full":"whole")<<','<<v.n<<','<<v.k<<','<<v.value<<','<<(v.exact?"exact":"upper_bound")<<'\n';if(o.combined_output&&v.exact)records.push_back({v.n,v.k,v.space,o.prime,v.value,o.k,path.string()});}
 out.close();if(!out)throw runtime_error("field values CSV write failed");filesystem::rename(temp,path);if(o.combined_output&&!records.empty())combined::merge(o.combined_directory,name,records);
 if(print_n){for(int space=0;space<2;space++){ostringstream line;line<<"FIELD_VALUES field=F"<<o.prime<<" space="<<(space?"full":"whole")<<" n="<<print_n<<" ";bool any=false;for(auto&v:values)if(v.n==print_n&&v.space==space){if(any)line<<' ';line<<"b"<<v.k<<'='<<(v.exact?"":"<=")<<v.value;any=true;}if(any)logline(line.str(),true);}}
}

// When the symmetry group's order is divisible by the coefficient prime,
// Reynolds averaging is unavailable. Fall back to exact sector-by-sector
// continuation instead of rejecting that prime.
int legacy_zero_search(const vector<char*>&arguments,const Options&options,int target,int start){
 logline("ZERO_BACKEND exact_legacy_prime_fallback; subgroup averaging is not valid in this characteristic",true);
 vector<string>extra{"--n",to_string(options.n),"--space","both"};
 vector<char*>call=arguments;
 for(auto&token:extra)call.push_back(const_cast<char*>(token.c_str()));
 int code=released_solver_main(int(call.size()),call.data());if(code)return code;
 auto output=options.directory/("results_"+instance_name(options.d)+"_k"+to_string(options.k)+"_"+coefficient_tag(options.prime)+"_both")/"betti.csv";
 ifstream csv(output);if(!csv)throw runtime_error("legacy fallback did not produce "+output.string());
 string row;getline(csv,row);if(row.find("full_b"+to_string(options.k))==string::npos)throw runtime_error("legacy fallback has no requested full Betti column");
 bool any=false;
 while(getline(csv,row)){
  if(row.empty())continue;
  vector<string>fields;istringstream ss(row);string cell;
  while(getline(ss,cell,','))fields.push_back(cell);
  if(fields.size()<size_t(2+2*(options.k+1)+1))throw runtime_error("incomplete legacy fallback Betti table");
  int n=stoi(fields[0]);if(n<start||n>options.n)continue;
  any=true;cpp_int whole,full;whole.set_string(fields[2+options.k]);full.set_string(fields[2+(options.k+1)+options.k]);
  logline("ZERO_TEST method=exact_legacy field=F"+to_string(options.prime)+" n="+to_string(n)+" k="+to_string(options.k)+" whole="+whole.str()+" full="+full.str(),true);
  if(full==0){
   auto cert=options.directory/("zero_"+instance_name(options.d)+"_k"+to_string(options.k)+"_n"+to_string(n)+"_p"+to_string(options.prime)+".json");
   ofstream out(cert);out<<"{\"schema\":\"hurwitz_zero_v1\",\"group\":"<<quote(instance_name(options.d))<<",\"degree\":"<<options.k<<",\"n\":"<<n<<",\"prime\":"<<options.prime<<",\"scope\":\"full_monodromy\",\"rational_zero\":true,\"all_larger_n\":false,\"method\":\"exact_legacy_finite_field\",\"field_betti_table\":"<<quote(output.string())<<",\"full_upper_bound\":0}\n";
   if(!out)throw runtime_error("failed writing legacy zero certificate");
   publish_zero(options,instance_name(options.d),n,cert,whole==0);
   cout<<"CERTIFIED_ZERO group="<<instance_name(options.d)<<" k="<<options.k<<" n="<<n<<" field=F"<<options.prime<<" implies=Q method=exact_legacy certificate="<<cert.string()<<endl;
   return 0;
  }
  if(target!=-1)break;
 }
 cout<<"ZERO_INCONCLUSIVE method=exact_legacy field=F"<<options.prime<<(any?" no zero in tested weights":" no weights in requested range")<<endl;
 return 2;
}

int main(int argc,char**argv){try{
 Settings settings;vector<char*>arguments{argv[0]};int target=-1;
 for(int i=1;i<argc;i++){string key=argv[i];auto value=[&](){if(i+1==argc)throw runtime_error("missing "+key);return string(argv[++i]);};
  if(key=="--help"||key=="-h")cout<<"Certified full-monodromy zero solver over an arbitrary prime field.\n  --zero-target N            test one weight with a capped prefix\n  --zero-start N             first weight to test in an incremental search\n  --zero-backend METHOD      hybrid (default), adaptive, sketch, dense, sparse\n  --zero-no-cache            ignore saved terminal bounds\n  --verify-symmetry          check cycles and equivariance exhaustively\nGeneral options:\n";
  if(key=="--verify-symmetry")verify_symmetry=true;else if(key=="--zero-target")target=stoi(value());else if(key=="--zero-start")settings.start=stoi(value());else if(key=="--zero-backend")settings.backend=value();else if(key=="--zero-trials")settings.trials=stoi(value());else if(key=="--zero-seed")settings.seed=stoull(value());else if(key=="--zero-oversampling")settings.oversampling=stod(value());else if(key=="--zero-no-reduction")settings.reduced=false;else if(key=="--zero-no-cache")settings.cache=false;else arguments.push_back(argv[i]);
 }
 if(settings.backend!="sketch"&&settings.backend!="hybrid"&&settings.backend!="dense"&&settings.backend!="sparse"&&settings.backend!="adaptive")throw runtime_error("--zero-backend must be hybrid, sketch, dense, sparse, or adaptive");if(settings.trials<1||settings.trials>100||!isfinite(settings.oversampling)||settings.oversampling<1)throw runtime_error("invalid zero sketch settings");
 auto options=parse_options(arguments.size(),arguments.data());if(options.self_test){self_test();return 0;}open_diagnostic_log(options.log_file);
#ifdef HUR_PACKED31
 if(options.prime!=31)throw runtime_error("the packed zero solver requires --prime 31; use hurwitz-zero-wide for other primes");
#endif
 zerocert::active_prime=options.prime;if(options.final_counts)throw runtime_error("use --zero-start instead of --final-counts-only");
 if(target!=-1){if(target<=options.k)throw runtime_error("--zero-target must exceed k");options.n=target;settings.start=target;resolution_degree_cap=target-options.k;}
 if(settings.start<0){int minimum=group_family==GroupFamily::symmetric?options.d-1:1;if(group_family==GroupFamily::catalog)for(auto&h:finite_instance->subgroups)if(h.members.size()==finite_instance->ambient.order)minimum=h.generators.size();settings.start=max(options.k+2,minimum);}if(settings.start<1)throw runtime_error("zero start must be positive");
 signal(SIGINT,[](int){interrupted=1;});signal(SIGTERM,[](int){interrupted=1;});configure_continuation(options.prime);

 Blas blas(thread_budget());logline("ZERO_BACKEND "+settings.backend+" BLAS="+blas.name,true);
 logline("THREADS budget="+to_string(thread_budget())+" sector_limit="+to_string(options.sector_worker_budget())+" internal_limit="+to_string(internal_workers())+" pivot_limit="+(pivot_entry_limit?to_string(pivot_entry_limit):string("auto"))+" initial_checkpoint_seconds="+to_string(sector_checkpoint_seconds),true);// Equivariant component initialization constructs the group and its rack.
 auto original_components=equivariant_components(options);
 // The legacy field backend handles characteristics dividing the symmetry order.
 // Check before taking the zero-search lock: the legacy solver takes its own.
 for(const auto&component:original_components){
  partition_blocks=component.blocks;init_words(min(options.k+2,options.n));
  Automorphisms symmetry(internal_symmetry,cyclic_symmetry,affine_symmetry,options.prime);
  if(symmetry.size%options.prime==0)return legacy_zero_search(arguments,options,target,settings.start);
 }
 RunLock run_lock(options.directory/"run.lock");if(target!=-1)options.directory/=string("target_n")+to_string(target)+"_cap"+to_string(resolution_degree_cap);
 auto components=equivariant_components(options);if(target!=-1)for(auto&c:components)c.config=hash_string(c.config,"zero_target_cap_v1|"+to_string(resolution_degree_cap));vector<unique_ptr<Engine>>engines;int common=options.n,latest=0,main_index=-1;
 for(size_t i=0;i<components.size();i++){auto&c=components[i];partition_blocks=c.blocks;init_words(min(options.k+2,options.n));auto e=make_unique<Engine>(options);if(filesystem::exists(c.path))e->load(c.path,c.config);else if(target!=-1&&filesystem::exists(original_components[i].path)){e->load(original_components[i].path,original_components[i].config);if(e->state.chain.completed>=target)e=make_unique<Engine>(options);else e->save(c.path,c.config);}e->work_directory=c.path.parent_path()/"orbit_work";e->work_config=c.config;common=min(common,e->state.chain.completed);latest=max(latest,e->state.chain.completed);if(main_blocks(c.blocks,options.d))main_index=i;engines.push_back(move(e));}
 if(main_index<0)throw runtime_error("missing whole-space component");int start=max(settings.start,latest+1);auto started=Clock::now();string name=instance_name(options.d);
 logline("ZERO_SEARCH group="+name+" k="+to_string(options.k)+" test_from="+to_string(start)+" max_n="+to_string(options.n)+" resolution_cap="+to_string(resolution_degree_cap),true);
 publish_field_values(options,name,components,engines,main_index);
 for(int n=common+1;n<=options.n;n++){
  if(n>=start){
   vector<Bound>bounds(components.size());cpp_int correction=0;
   for(size_t i=0;i<components.size();i++)if(int(i)!=main_index){auto&c=components[i];partition_blocks=c.blocks;init_words(min(options.k+2,options.n));bounds[i]=cached_bound(*engines[i],c,n,settings,blas,true);correction+=c.coefficient*bounds[i].value;}
   auto budgets=proper_sector_budgets(components,engines,bounds,main_index,n,-correction);auto&c=components[main_index];partition_blocks=c.blocks;init_words(min(options.k+2,options.n));bounds[main_index]=cached_bound(*engines[main_index],c,n,settings,blas,settings.backend=="dense"||settings.backend=="sparse",&budgets);cpp_int upper=bounds[main_index].value+correction;
   if(upper>0&&target!=-1&&!bounds[main_index].exact){auto fallback=settings;fallback.backend="adaptive";bounds[main_index]=cached_bound(*engines[main_index],c,n,fallback,blas,true,&budgets);upper=bounds[main_index].value+correction;logline("ZERO_FALLBACK exact terminal count; no new cycle maps",true);}
   if(correction>0||upper<0)throw runtime_error("inconsistent proper-monodromy correction");
   logline("ZERO_TEST group="+name+" n="+to_string(n)+" k="+to_string(options.k)+" whole_upper="+to_string(bounds[main_index].value)+" proper_contribution="+(-correction).str()+" full_upper="+upper.str(),true);
   {bool exact=bounds[main_index].exact||upper==0;vector<FieldValue>terminal;if(options.space!="full")terminal.push_back({n,options.k,0,cpp_int(bounds[main_index].value),exact});if(options.space!="whole")terminal.push_back({n,options.k,1,upper,exact});publish_field_values(options,name,components,engines,main_index,n,terminal);}
   if(upper==0){
    auto path=options.directory/("zero_"+name+"_k"+to_string(options.k)+"_n"+to_string(n)+"_p"+to_string(options.prime)+".json");filesystem::create_directories(path.parent_path());auto temporary=filesystem::path(path.string()+".tmp");ofstream out(temporary);out<<"{\"schema\":\"hurwitz_zero_v2\",\"group\":"<<quote(name)<<",\"degree\":"<<options.k<<",\"n\":"<<n<<",\"prime\":"<<options.prime<<",\"scope\":\"full_monodromy\",\"rational_zero\":true,\"all_larger_n\":false,\"target_only\":"<<(target!=-1?"true":"false")<<",\"resolution_cap\":"<<(target!=-1?to_string(resolution_degree_cap):"null")<<",\"backend\":"<<quote(settings.backend)<<",\"randomness_can_only_cause_inconclusive\":true,\"checkpoint_directory\":"<<quote(options.directory.string())<<",\"whole_upper_bound\":"<<bounds[main_index].value<<",\"proper_monodromy_dimension\":"<<(-correction).str()<<",\"full_upper_bound\":0,\"components\":[";
    for(size_t i=0;i<components.size();i++){if(i)out<<',';auto&ci=components[i];out<<"{\"tag\":"<<quote(ci.tag)<<",\"mobius_coefficient\":"<<ci.coefficient.str()<<",\"source_digest\":\""<<source_digest(ci.path,*engines[i])<<"\",\"bound\":";json_bound(out,bounds[i]);out<<'}';}out<<"]}\n";out.close();if(!out)throw runtime_error("certificate write failed");filesystem::rename(temporary,path);
    publish_zero(options,name,n,path,bounds[main_index].value==0);cout<<"CERTIFIED_ZERO group="<<name<<" k="<<options.k<<" n="<<n<<" field=F"<<options.prime<<" implies=Q elapsed="<<elapsed(started)<<" certificate="<<path.string()<<endl;return 0;
   }
   if(target!=-1){cout<<"ZERO_INCONCLUSIVE target="<<n<<(bounds[main_index].exact?" exact_full_field_dimension=":" full_field_upper_bound=")<<upper.str()<<endl;return 2;}
  }
  for(size_t i=0;i<components.size();i++){auto&c=components[i];auto&e=*engines[i];if(e.state.chain.completed>=n)continue;partition_blocks=c.blocks;init_words(min(options.k+2,options.n));auto beta=e.advance(n);if(target!=-1)for(int j=0;j<=options.k;j++)if(n-j>resolution_degree_cap)e.state.chain.history.back()[j]=UINT64_MAX;e.save(c.path,c.config);filesystem::remove_all(e.work_directory/("n"+to_string(n)));}
  if(n>=start){cpp_int actual=0;for(size_t i=0;i<components.size();i++)actual+=components[i].coefficient*engines[i]->state.chain.history.at(n-1).at(options.k);if(actual<0)throw runtime_error("negative full-monodromy Betti number");if(actual==0){auto path=options.directory/("zero_"+name+"_k"+to_string(options.k)+"_n"+to_string(n)+"_p"+to_string(options.prime)+".json");auto temp=filesystem::path(path.string()+".tmp");ofstream out(temp);out<<"{\"schema\":\"hurwitz_zero_v1\",\"group\":"<<quote(name)<<",\"degree\":"<<options.k<<",\"n\":"<<n<<",\"prime\":"<<options.prime<<",\"scope\":\"full_monodromy\",\"rational_zero\":true,\"all_larger_n\":false,\"method\":\"exact_continuation_fallback\",\"full_upper_bound\":0}\n";out.close();if(!out)throw runtime_error("fallback certificate write failed");filesystem::rename(temp,path);publish_field_values(options,name,components,engines,main_index,n);publish_zero(options,name,n,path,engines[main_index]->state.chain.history.at(n-1).at(options.k)==0);cout<<"CERTIFIED_ZERO group="<<name<<" k="<<options.k<<" n="<<n<<" fallback=exact_continuation certificate="<<path.string()<<endl;return 0;}}
  publish_field_values(options,name,components,engines,main_index,n);hur_profile::print("prefix_n"+to_string(n),true);
  logline("ZERO_PREFIX completed="+to_string(n)+" elapsed="+to_string(elapsed(started))+" RAM_MiB="+to_string(budget_bytes()/1048576.),true);
 }
 cout<<"ZERO_INCONCLUSIVE no zero certified in requested tested weights"<<endl;return 2;
}catch(const exception&e){cerr<<"ERROR "<<e.what()<<endl;return interrupted?130:1;}}
