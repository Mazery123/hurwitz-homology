#pragma once
// Runtime symmetric-group products, including Young subgroups used in
// partition-lattice inversion. No array indexed by all words is required.
#include "finite_groups.hpp"
enum class GroupFamily { symmetric, dihedral, catalog };
inline GroupFamily group_family=GroupFamily::symmetric;
inline shared_ptr<finite_groups::Instance>finite_instance;
inline string instance_name(int d){return group_family==GroupFamily::catalog?finite_instance->ambient.name:string(group_family==GroupFamily::dihedral?"D":"S")+to_string(d);}
inline vector<int>whole_blocks(int d){return {group_family==GroupFamily::catalog?int(finite_instance->main_component):d};}
inline bool main_blocks(const vector<int>&blocks,int d){return blocks==whole_blocks(d);}
inline int symmetric_degree=0,alphabet=0;
inline vector<int> partition_blocks;
inline vector<uint64_t> pw,word_offsets;
inline vector<uint32_t> group_inv,group_parity,letters;
inline vector<vector<uint32_t>> rack;
inline shared_ptr<const vector<uint32_t>> cached_s7_products;
struct PermutationGroup{
 shared_ptr<const vector<uint32_t>>shared_products;
 uint32_t order=1;int degree=0;vector<int>blocks,starts;vector<uint32_t>factorials,strides;
 vector<uint8_t>perms;vector<uint32_t>table,left_letter,right_letter,inverse_left_letter,length;
 vector<vector<uint8_t>>reachable;
 uint32_t rank(const uint8_t*p)const{uint64_t answer=0;
  for(size_t block=0;block<blocks.size();block++){int start=starts[block],n=blocks[block];uint32_t value=0;
   for(int i=0;i<n;i++){int less=0;for(int j=i+1;j<n;j++)less+=p[start+j]<p[start+i];value+=less*factorials[n-i-1];}answer+=uint64_t(value)*strides[block];}
  if(answer>=order)throw runtime_error("permutation encoding failed");return uint32_t(answer);
 }
 uint32_t raw_mul(uint32_t g,uint32_t h)const{array<uint8_t,32>p{};for(int i=0;i<degree;i++)p[i]=perms[size_t(g)*degree+perms[size_t(h)*degree+i]];return rank(p.data());}
 function<uint32_t(uint32_t,uint32_t)>component_mul;
 uint32_t mul(uint32_t g,uint32_t h)const{return shared_products?(*shared_products)[size_t(g)*order+h]:!table.empty()?table[size_t(g)*order+h]:component_mul?component_mul(g,h):raw_mul(g,h);}
 explicit PermutationGroup(vector<int>parts):blocks(move(parts)){
  if(group_family==GroupFamily::catalog){
   if(blocks.size()!=1||blocks[0]<0||unsigned(blocks[0])>=finite_instance->components.size())throw runtime_error("invalid finite subgroup component");
   const auto&c=finite_instance->components[blocks[0]];order=c.members.size();degree=finite_instance->ambient.parameter;table=c.table;
   if(table.empty()){auto*ambient=&finite_instance->ambient;auto*component=&c;component_mul=[ambient,component](uint32_t g,uint32_t h){return component->parent_to_local.get(ambient->mul(component->members[g],component->members[h]));};}letters=c.letters;group_inv=c.inverse;alphabet=letters.size();group_parity.assign(order,0);length.assign(order,0);rack.assign(alphabet,vector<uint32_t>(alphabet));
   if(auto&rt=finite_instance->ambient.rack_table;!rt.empty()){for(int b=0;b<alphabet;b++)for(int a=0;a<alphabet;a++)rack[b][a]=rt[size_t(b)*alphabet+a];}
   else for(int b=0;b<alphabet;b++)for(int a=0;a<alphabet;a++){auto image=mul(mul(group_inv[letters[b]],letters[a]),letters[b]);auto at=lower_bound(letters.begin(),letters.end(),image);if(at==letters.end()||*at!=image)throw runtime_error("selected class intersection is not a rack");rack[b][a]=at-letters.begin();}
   left_letter.resize(uint64_t(order)*alphabet);right_letter.resize(uint64_t(order)*alphabet);inverse_left_letter.resize(uint64_t(order)*alphabet);
   for(uint32_t g=0;g<order;g++)for(int a=0;a<alphabet;a++){left_letter[size_t(g)*alphabet+a]=mul(letters[a],g);right_letter[size_t(g)*alphabet+a]=mul(g,letters[a]);inverse_left_letter[size_t(g)*alphabet+a]=mul(group_inv[letters[a]],g);}
   reachable.assign(1,vector<uint8_t>(order));reachable[0][0]=1;return;
  }
  if(group_family==GroupFamily::dihedral){
  // IDs i+m*eps encode (rotation,reflection parity).
  // (i,eps)(j,eta)=(i+(-1)^eps*j,eps+eta).
  if(blocks.size()!=1||blocks[0]<1)throw runtime_error("dihedral adapter requires a positive modulus");
  int m=blocks[0];degree=m;order=2*m;alphabet=m;
  auto norm=[&](int a){a%=m;if(a<0)a+=m;return a;};
  check_resources(uint64_t(order)*order*4+uint64_t(order)*alphabet*8);
  table.resize(uint64_t(order)*order);group_inv.resize(order);group_parity.resize(order);length.resize(order);
  for(uint32_t g=0;g<order;g++){
   int a=g%m,eps=g/m;group_parity[g]=eps;group_inv[g]=eps?g:norm(-a);length[g]=eps?1:(a?2:0);
   for(uint32_t h=0;h<order;h++){int b=h%m,eta=h/m;table[size_t(g)*order+h]=norm(a+(eps?-b:b))+m*(eps^eta);}
  }
  letters.resize(m);rack.assign(m,vector<uint32_t>(m));
  for(int a=0;a<m;a++){letters[a]=m+a;for(int b=0;b<m;b++)rack[b][a]=norm(2*b-a);}
  left_letter.resize(uint64_t(order)*m);right_letter.resize(uint64_t(order)*m);
  for(uint32_t g=0;g<order;g++)for(int a=0;a<m;a++){
   left_letter[size_t(g)*m+a]=mul(letters[a],g);right_letter[size_t(g)*m+a]=mul(g,letters[a]);
  }
   return;
  }
  blocks.erase(remove(blocks.begin(),blocks.end(),1),blocks.end());degree=accumulate(blocks.begin(),blocks.end(),0);
  if(degree>32)throw runtime_error("permutation state space exceeds this implementation's machine encoding");
  int largest=blocks.empty()?0:*max_element(blocks.begin(),blocks.end());factorials.assign(largest+1,1);
  for(int i=1;i<=largest;i++){uint64_t f=uint64_t(factorials[i-1])*i;if(f>UINT32_MAX)throw runtime_error("group state space exceeds 32-bit indexing");factorials[i]=f;}
  uint64_t size=1;int start=0;for(int n:blocks){starts.push_back(start);start+=n;strides.push_back(size);size*=factorials[n];if(size>UINT32_MAX)throw runtime_error("group state space exceeds 32-bit indexing");}
  order=size;uint64_t bytes=size*max(1,degree)+size*16;check_resources(bytes);
  perms.resize(size*degree);group_inv.resize(size);group_parity.resize(size);length.resize(size);
  for(uint32_t g=0;g<order;g++){
   for(size_t b=0;b<blocks.size();b++){int n=blocks[b],offset=starts[b];uint32_t local=(g/strides[b])%factorials[n];vector<uint8_t>available(n);iota(available.begin(),available.end(),offset);
    for(int i=0;i<n;i++){auto index=local/factorials[n-i-1];local%=factorials[n-i-1];perms[size_t(g)*degree+offset+i]=available[index];available.erase(available.begin()+index);}}
   array<uint8_t,32>inverse{};int parity=0;for(int i=0;i<degree;i++){inverse[perms[size_t(g)*degree+i]]=i;for(int j=i+1;j<degree;j++)parity^=perms[size_t(g)*degree+i]>perms[size_t(g)*degree+j];}group_inv[g]=rank(inverse.data());group_parity[g]=parity;
   array<bool,32>seen{};int cycles=0;for(int i=0;i<degree;i++)if(!seen[i]){cycles++;int j=i;do{seen[j]=true;j=perms[size_t(g)*degree+j];}while(j!=i);}length[g]=degree-cycles;
  }
  letters.clear();vector<pair<int,int>>pairs;array<uint8_t,32>p{};iota(p.begin(),p.end(),0);
  for(size_t b=0;b<blocks.size();b++)for(int i=starts[b];i<starts[b]+blocks[b];i++)for(int j=i+1;j<starts[b]+blocks[b];j++){swap(p[i],p[j]);letters.push_back(rank(p.data()));pairs.push_back({i,j});swap(p[i],p[j]);}
  alphabet=letters.size();rack.assign(alphabet,vector<uint32_t>(alphabet));
  for(int b=0;b<alphabet;b++)for(int a=0;a<alphabet;a++){auto [i,j]=pairs[a];auto [u,v]=pairs[b];auto act=[&](int x){return x==u?v:x==v?u:x;};i=act(i);j=act(j);if(i>j)swap(i,j);auto found=find(pairs.begin(),pairs.end(),make_pair(i,j));if(found==pairs.end())throw runtime_error("rack is not closed");rack[b][a]=found-pairs.begin();}
  if(blocks==vector<int>{7}&&uint64_t(order)*order*4<=min<uint64_t>(128ull<<20,memory_limit/12)){
   if(!cached_s7_products){check_resources(uint64_t(order)*order*4);auto t=make_shared<vector<uint32_t>>(uint64_t(order)*order);for(uint32_t g=0;g<order;g++)for(uint32_t h=0;h<order;h++)(*t)[size_t(g)*order+h]=raw_mul(g,h);cached_s7_products=t;}shared_products=cached_s7_products;
  }
  if(uint64_t(order)*order*4<=min<uint64_t>(64ull<<20,memory_limit/32)){check_resources(uint64_t(order)*order*4);table.resize(uint64_t(order)*order);for(uint32_t g=0;g<order;g++)for(uint32_t h=0;h<order;h++)table[size_t(g)*order+h]=raw_mul(g,h);}
  check_resources(uint64_t(order)*alphabet*8);left_letter.resize(uint64_t(order)*alphabet);right_letter.resize(uint64_t(order)*alphabet);
  for(uint32_t g=0;g<order;g++)for(int a=0;a<alphabet;a++){left_letter[size_t(g)*alphabet+a]=mul(letters[a],g);right_letter[size_t(g)*alphabet+a]=mul(g,letters[a]);}
 }
};
inline unique_ptr<PermutationGroup>group;
struct MulProxy{struct Row{uint32_t g;uint32_t operator[](uint32_t h)const{return group->mul(g,h);}};Row operator[](uint32_t g)const{return {g};}size_t size()const{return group->order;}};
inline MulProxy group_mul;
struct WordTables{
 vector<vector<uint64_t>>counts;
 struct Dense{vector<uint32_t>product,index;vector<vector<uint64_t>>words;};
 vector<unique_ptr<Dense>>dense;
 explicit WordTables(int maximum){
  if(maximum>32)throw runtime_error("shuffle coefficient encoding requires working word lengths <=32");pw.assign(maximum+1,1);word_offsets.assign(maximum+1,0);
  for(int r=1;r<=maximum;r++){if(alphabet&&pw[r-1]>UINT64_MAX/uint64_t(alphabet))throw runtime_error("word encoding exceeds 64 bits; lower --k");pw[r]=pw[r-1]*alphabet;if(UINT64_MAX-word_offsets[r-1]<pw[r-1])throw runtime_error("word encoding overflow");word_offsets[r]=word_offsets[r-1]+pw[r-1];if(pw[r]&&word_offsets[r]>UINT64_MAX-(pw[r]-1))throw runtime_error("shuffle key encoding exceeds 64 bits");}
  check_resources(uint64_t(maximum+1)*group->order*8);counts.assign(maximum+1,vector<uint64_t>(group->order));counts[0][0]=1;
  const auto&predecessors=group_family==GroupFamily::catalog?group->inverse_left_letter:group->left_letter;
  for(int r=1;r<=maximum;r++)for(uint32_t g=0;g<group->order;g++){uint64_t value=0;for(int a=0;a<alphabet;a++){auto v=counts[r-1][predecessors[size_t(g)*alphabet+a]];if(UINT64_MAX-value<v)throw runtime_error("word count overflow");value+=v;}counts[r][g]=value;}
  dense.resize(maximum+1);uint64_t used=0;
  for(int r=0;r<=maximum;r++){
   auto overhead=uint64_t(group->order)*sizeof(vector<uint64_t>);if(pw[r]>(word_cache_limit-min(used,word_cache_limit))/16||overhead>word_cache_limit-min(used,word_cache_limit))break;
   uint64_t bytes=pw[r]*16+overhead;if(bytes>word_cache_limit-used)break;check_resources(bytes);auto d=make_unique<Dense>();d->product.resize(pw[r]);d->index.resize(pw[r]);d->words.resize(group->order);
   for(uint32_t g=0;g<group->order;g++){if(counts[r][g]>UINT32_MAX)throw runtime_error("word sector exceeds 32-bit matrix indexing");d->words[g].reserve(counts[r][g]);}
   for(uint64_t word=0;word<pw[r];word++){uint32_t g=0;if(r)g=group->left_letter[size_t(dense[r-1]->product[word%pw[r-1]])*alphabet+word/pw[r-1]];d->product[word]=g;d->index[word]=d->words[g].size();d->words[g].push_back(word);}
   dense[r]=move(d);used+=bytes;
  }
  logline("word index: group_order="+to_string(group->order)+" alphabet="+to_string(alphabet)+" max_length="+to_string(maximum)+" dense_cache_MiB="+to_string(used/1048576.)+"; longer words use product-count DP");
 }
 uint32_t product(int r,uint64_t word)const{if(dense[r])return dense[r]->product[word];uint32_t g=0;for(int i=r-1;i>=0;i--){auto a=word/pw[i];word%=pw[i];g=group->right_letter[size_t(g)*alphabet+a];}return g;}
 uint32_t index(int r,uint64_t word)const{if(dense[r])return dense[r]->index[word];uint64_t answer=0;uint32_t g=product(r,word);const auto&predecessors=group_family==GroupFamily::catalog?group->inverse_left_letter:group->left_letter;
  for(int i=r-1;i>=0;i--){auto a=word/pw[i];word%=pw[i];for(uint32_t b=0;b<a;b++)answer+=counts[i][predecessors[size_t(g)*alphabet+b]];g=predecessors[size_t(g)*alphabet+a];}
  if(answer>UINT32_MAX)throw runtime_error("word sector exceeds 32-bit matrix indexing");return answer;
 }
 uint64_t word(int r,uint32_t g,uint64_t coordinate)const{if(coordinate>=counts[r][g])throw runtime_error("bad word coordinate");if(dense[r])return dense[r]->words[g][coordinate];uint64_t answer=0;const auto&predecessors=group_family==GroupFamily::catalog?group->inverse_left_letter:group->left_letter;
  for(int i=r-1;i>=0;i--){bool found=false;for(int a=0;a<alphabet;a++){auto next=predecessors[size_t(g)*alphabet+a];auto count=counts[i][next];if(coordinate>=count)coordinate-=count;else{answer+=uint64_t(a)*pw[i];g=next;found=true;break;}}if(!found)throw runtime_error("word unranking failed");}return answer;
 }
};
inline unique_ptr<WordTables>word_tables;
inline uint64_t word_tables_epoch=0;
struct BoundaryProxy{struct Level{int r;uint32_t operator[](uint64_t w)const{return word_tables->product(r,w);}};Level operator[](int r)const{return {r};}};
inline BoundaryProxy boundary;
struct IndexProxy{struct Level{int r;uint32_t operator[](uint64_t w)const{return word_tables->index(r,w);}};Level operator[](int r)const{return {r};}};
inline IndexProxy word_index;
struct SectorWordsProxy{struct Words{int r;uint32_t s;uint64_t size()const{return word_tables->counts[r][s];}uint64_t operator[](uint64_t i)const{return word_tables->word(r,s,i);}};struct Level{int r;Words operator[](uint32_t s)const{return {r,s};}Words at(uint32_t s)const{return {r,s};}};Level operator[](int r)const{return {r};}Level at(int r)const{return {r};}};
inline SectorWordsProxy sector_words;
struct ConjugationProxy{struct Words{int b,r;uint64_t operator[](uint64_t word)const{uint64_t out=0;for(int i=r-1;i>=0;i--){auto a=word/pw[i];word%=pw[i];out+=uint64_t(rack[b][a])*pw[i];}return out;}};struct Level{int b;Words operator[](int r)const{return {b,r};}};Level operator[](int b)const{return {b};}};
inline ConjugationProxy conjugated;
inline uint64_t sector_word(int r,int s,uint32_t coordinate){return word_tables->word(r,s,coordinate);}
inline vector<int>weight_sectors(int w){vector<int>out;if(!alphabet)return out;
 if(group_family==GroupFamily::catalog){
  while(group->reachable.size()<=unsigned(w)){check_resources();vector<uint8_t>next(group->order);for(uint32_t g=0;g<group->order;g++)if(group->reachable.back()[g])for(int a=0;a<alphabet;a++)next[group->right_letter[size_t(g)*alphabet+a]]=1;group->reachable.push_back(move(next));}
  for(uint32_t g=0;g<group->order;g++)if(group->reachable[w][g])out.push_back(g);return out;
 }
 for(uint32_t g=0;g<group->order;g++)if(group_parity[g]==unsigned(w%2)&&group->length[g]<=unsigned(w))out.push_back(g);return out;}
inline void init_words(int maximum){
 static GroupFamily cached_family=GroupFamily::symmetric;static vector<int>cached_blocks;static int cached_max=-1;static uint64_t cached_budget=0,cached_instance=0;
 auto identity=group_family==GroupFamily::catalog?finite_instance->digest:0;
 if(word_tables&&group&&cached_family==group_family&&cached_blocks==partition_blocks&&cached_max==maximum&&cached_budget==word_cache_limit&&cached_instance==identity)return;
 cached_family=group_family;cached_blocks=partition_blocks;cached_max=maximum;cached_budget=word_cache_limit;cached_instance=identity;
 word_tables.reset();group.reset();group=make_unique<PermutationGroup>(partition_blocks);word_tables=make_unique<WordTables>(maximum);word_tables_epoch++;}

// Conjugating all letters (or applying a dihedral rack automorphism) is an
// isomorphism of product-sector complexes over every coefficient field.
// Only endpoint counts use these orbits: continuation maps still need all sectors.
inline vector<pair<int,uint32_t>>weight_sector_orbits(int w){
 if(group_family==GroupFamily::catalog){vector<pair<int,uint32_t>>out;vector<uint8_t>seen(group->order);auto&actions=finite_instance->components[partition_blocks.at(0)].sector_automorphisms;for(auto s:weight_sectors(w))if(!seen[s]){set<uint32_t>orbit;for(auto&a:actions)orbit.insert(a[s]);for(auto t:orbit)seen[t]=1;out.push_back({s,orbit.size()});}return out;}
 map<vector<int>,pair<int,uint32_t>>orbits;
 for(auto s:weight_sectors(w)){
  vector<int>key;
  if(group_family==GroupFamily::dihedral){int m=group->degree;key={w%2?-1:gcd(s%m,m)};}
  else{
   vector<pair<int,vector<int>>>factors;
   for(size_t b=0;b<group->blocks.size();b++){
    int start=group->starts[b],end=start+group->blocks[b];vector<int>cycles;vector<uint8_t>seen(group->degree);
    for(int i=start;i<end;i++)if(!seen[i]){int j=i,n=0;do{seen[j]=1;n++;j=group->perms[size_t(s)*group->degree+j];}while(j!=i);cycles.push_back(n);}
    sort(cycles.begin(),cycles.end());factors.push_back({group->blocks[b],move(cycles)});
   }
   // Equal Young factors can be permuted by a letter relabeling. Sorting
   // their cycle types uses the normalizer, beyond inner conjugation alone.
   sort(factors.begin(),factors.end());for(auto&factor:factors){key.push_back(factor.first);key.insert(key.end(),factor.second.begin(),factor.second.end());key.push_back(0);}
  }
  auto [it,inserted]=orbits.emplace(key,make_pair(s,0u));(void)inserted;it->second.second++;
 }
 vector<pair<int,uint32_t>>out;for(auto&kv:orbits)out.push_back(kv.second);sort(out.begin(),out.end());return out;
}
