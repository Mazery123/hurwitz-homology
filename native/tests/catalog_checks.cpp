#define HUR_EQUIVARIANT_CONTINUATION
#include "../src/checkpoint.hpp"
#include "../src/combined.hpp"
#include "../src/equivariant/action.hpp"
using namespace finite_groups;
int main(int argc,char**argv){try{
 progress_mode="quiet";memory_limit=4ull<<30;worker_threads=3;word_cache_limit=16ull<<20;
 ofstream dump;if(argc==3&&string(argv[1])=="--dump"){dump.open(argv[2]);if(!dump)throw runtime_error("cannot write catalog test data");dump<<'[';}
 combined::CsvReader input("data/instances.csv");vector<string>row;input.row(row);int count=0;bool first=true;
 while(input.row(row)){
  auto name=row.at(0);if(find(names().begin(),names().end(),name)==names().end())continue;
  group_family=GroupFamily::catalog;finite_instance=make_shared<Instance>(name);auto&instance=*finite_instance;auto&g=instance.ambient;
  if(g.order!=stoul(row.at(2))||g.letters.size()!=stoul(row.at(4)))throw runtime_error("workbook definition mismatch for "+name);
  for(auto&h:instance.subgroups){cpp_int mu=0;for(auto&k:instance.subgroups)if(includes(k.members.begin(),k.members.end(),h.members.begin(),h.members.end()))mu+=k.mobius;if(mu!=(h.members.size()==g.order?1:0))throw runtime_error("subgroup Mobius recurrence failed");
   if(h.members.size()==1)continue;auto&c=instance.components[h.component];for(auto a:h.members)for(auto b:h.members)if(c.table[size_t(h.to_component[a])*c.members.size()+h.to_component[b]]!=unsigned(h.to_component[g.mul(a,b)]))throw runtime_error("subgroup transporter is not an isomorphism");
  }
  cpp_int predicted=0;for(auto&c:instance.components)predicted+=c.coefficient*c.letters.size()*c.letters.size();uint64_t actual=0;for(auto a:g.letters)for(auto b:g.letters)actual+=generated(g,{a,b}).size()==g.order;if(predicted!=actual)throw runtime_error("full-monodromy pair correction failed");
  for(uint32_t id=0;id<instance.components.size();id++){
   partition_blocks={int(id)};init_words(3);equivariant::Automorphisms actions(false,false,false,31);if(actions.size%31==0)throw runtime_error("noninvertible averaging order retained");
   for(uint32_t a=0;a<group->order;a++)if(group_mul[a][group_inv[a]]||group_mul[group_inv[a]][a])throw runtime_error("group inverse failed");
   for(int a=0;a<alphabet;a++)for(int b=0;b<alphabet;b++)if(group_mul[letters[a]][letters[b]]!=group_mul[letters[b]][letters[rack[b][a]]])throw runtime_error("braiding changed product");
   // Full word enumeration is bounded; proper subgroup tables are checked too.
   int maximum=id==instance.main_component?3:2;
   for(auto budget:{uint64_t(16ull<<20),uint64_t(0)}){word_cache_limit=budget;init_words(3);for(int r=0;r<=maximum;r++){vector<uint8_t>seen(group->order);for(uint64_t w=0;w<pw[r];w++){auto product=boundary[r][w];seen[product]=1;if(sector_word(r,product,word_index[r][w])!=w)throw runtime_error("dense/DP word indexing differs");}vector<int>expected;for(uint32_t a=0;a<group->order;a++)if(seen[a])expected.push_back(a);if(weight_sectors(r)!=expected)throw runtime_error("exact-weight reachability differs");}}
  }
  partition_blocks=whole_blocks(g.parameter);word_cache_limit=16ull<<20;init_words(3);
  if(dump){if(!first)dump<<',';first=false;dump<<"{\"name\":\""<<name<<"\",\"order\":"<<g.order<<",\"letters\":[";for(size_t i=0;i<g.letters.size();i++){if(i)dump<<',';dump<<g.letters[i];}dump<<"],\"inverse\":[";for(size_t i=0;i<g.inverse.size();i++){if(i)dump<<',';dump<<g.inverse[i];}dump<<"],\"table\":[";for(size_t i=0;i<g.table.size();i++){if(i)dump<<',';dump<<g.table[i];}dump<<"],\"rack\":[";for(size_t b=0;b<rack.size();b++){if(b)dump<<',';dump<<'[';for(size_t a=0;a<rack[b].size();a++){if(a)dump<<',';dump<<rack[b][a];}dump<<']';}dump<<"]}";}
  count++;
 }
 if(dump)dump<<"]\n";if(count!=int(names().size()))throw runtime_error("workbook catalog coverage incomplete");cout<<"PASS "<<count<<" finite instances: workbook definitions, subgroup Mobius inversion and transporters, invertible symmetries, product-preserving braiding, exact sectors and dense/DP indexing\n";return 0;
 }catch(const exception&e){cerr<<"ERROR "<<e.what()<<'\n';return 1;}}
