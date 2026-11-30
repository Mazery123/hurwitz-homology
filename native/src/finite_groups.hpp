#pragma once
#include "platform.hpp"
#include <set>
#include <regex>

// Explicit finite groups. Elements retain the full group, including its
// centre; replacing a group by its conjugation image would change monodromy.
namespace finite_groups {
using Elements=vector<uint32_t>;
inline constexpr uint64_t max_permutation_group=10000000;
// Hur-only runs need just the whole group: skip the class-generated subgroup lattice.
inline bool finite_main_only=false;
struct Group {
 string name;uint32_t order=0;int parameter=0;
 Elements table,inverse,letters,file_letters;
 // Optional explicit rack (non-faithful racks): rack_table[b*size+a] is a^b in file order. Letters then
 // keep file order and may repeat a group element; the group only grades words by their product.
 Elements rack_table;
 // Large groups have no table: elements are permutations of 0..degree-1 (rack
 // convention "apply a, then b"), indexed by an open-addressing hash.
 int degree=0;vector<uint8_t>perms;vector<uint32_t>slots;
 uint64_t hash_perm(const uint8_t*p)const{uint64_t h=1469598103934665603ull;for(int i=0;i<degree;i++){h^=p[i];h*=1099511628211ull;}return h^(h>>31);}
 uint32_t find_perm(const uint8_t*p)const{size_t mask=slots.size()-1;for(size_t i=hash_perm(p)&mask;;i=(i+1)&mask){auto s=slots[i];if(s==UINT32_MAX||memcmp(&perms[size_t(s)*degree],p,degree)==0)return s;}}
 void insert_slot(uint32_t id){size_t mask=slots.size()-1,i=hash_perm(&perms[size_t(id)*degree])&mask;while(slots[i]!=UINT32_MAX)i=(i+1)&mask;slots[i]=id;}
 uint32_t add_perm(const uint8_t*p){
  auto found=find_perm(p);if(found!=UINT32_MAX)return found;
  if(order>=max_permutation_group)throw runtime_error("rack file: group order exceeds "+to_string(max_permutation_group));
  uint32_t id=order++;perms.insert(perms.end(),p,p+degree);
  if(uint64_t(order)*2>slots.size()){slots.assign(slots.size()*2,UINT32_MAX);for(uint32_t j=0;j<order;j++)insert_slot(j);}else insert_slot(id);
  return id;
 }
 uint32_t mul(uint32_t a,uint32_t b)const{
  if(!table.empty())return table[size_t(a)*order+b];
  array<uint8_t,256>p;const uint8_t*x=&perms[size_t(a)*degree],*y=&perms[size_t(b)*degree];
  for(int i=0;i<degree;i++)p[i]=y[x[i]];return find_perm(p.data());
 }
 uint32_t conjugate(uint32_t h,uint32_t a)const{return mul(mul(h,a),inverse[h]);}
 void finish(uint32_t representative){
  inverse.resize(order);
  for(uint32_t g=0;g<order;g++){
   if(mul(0,g)!=g||mul(g,0)!=g)throw runtime_error("finite group identity mismatch");
   auto at=find(table.begin()+size_t(g)*order,table.begin()+size_t(g+1)*order,0u);
   if(at==table.begin()+size_t(g+1)*order)throw runtime_error("finite group inverse missing");
   inverse[g]=at-(table.begin()+size_t(g)*order);
  }
  set<uint32_t>c;for(uint32_t h=0;h<order;h++)c.insert(conjugate(h,representative));letters.assign(c.begin(),c.end());
 }
};
inline Elements generated(const Group&g,const Elements&generators){
 vector<uint8_t>seen(g.order);Elements queue{0};seen[0]=1;
 for(size_t i=0;i<queue.size();i++)for(auto a:generators){auto h=g.mul(queue[i],a);if(!seen[h]){seen[h]=1;queue.push_back(h);}}
 sort(queue.begin(),queue.end());return queue;
}
struct Field {
 int q;
 int add(int a,int b)const{
  if(q==8)return a^b;
  if(q==9)return (a%3+b%3)%3+3*((a/3+b/3)%3);
  return (a+b)%q;
 }
 int neg(int a)const{if(q==8)return a;if(q==9)return (3-a%3)%3+3*((3-a/3)%3);return (q-a)%q;}
 int mul(int a,int b)const{
  if(q==8){int out=0;while(b){if(b&1)out^=a;b>>=1;a<<=1;if(a&8)a^=11;}return out;}
  if(q==9)return ((a%3)*(b%3)-(a/3)*(b/3)+9)%3+3*(((a%3)*(b/3)+(a/3)*(b%3))%3);
  return a*b%q;
 }
};
struct Cyclic9 {
 static constexpr int q=9;
 int add(int a,int b)const{return (a+b)%q;}
 int mul(int a,int b)const{return a*b%q;}
};
template<class Kernel,class Apply>
inline Group affine_semidirect(const Kernel& kernel,uint32_t complement_order,
                              const string& name,Apply apply){
 const uint32_t q=kernel.q;
 Group g;
 g.name=name;
 g.parameter=q;
 g.order=q*complement_order;
 g.table.resize(size_t(g.order)*g.order);
 for(uint32_t left=0;left<g.order;left++){
  const uint32_t exponent=left/q;
  for(uint32_t right=0;right<g.order;right++){
   const uint32_t translation=kernel.add(left%q,apply(exponent,right%q));
   const uint32_t power=(exponent+right/q)%complement_order;
   g.table[size_t(left)*g.order+right]=translation+q*power;
  }
 }
 g.finish(q);
 return g;
}
template<class Kernel>
inline Group affine_multiplier(const Kernel& kernel,int multiplier,const string& name){
 Elements powers{1};
 int power=multiplier;
 while(power!=1){
  if(!power||powers.size()>unsigned(kernel.q))throw runtime_error("invalid affine multiplier");
  powers.push_back(power);
  power=kernel.mul(power,multiplier);
 }
 return affine_semidirect(kernel,powers.size(),name,[&](uint32_t exponent,uint32_t label){
  return kernel.mul(powers[exponent],label);
 });
}
inline Group affine(int q,int t,const string& name){
 return affine_multiplier(Field{q},t,name);
}
inline Group affine9_jordan6(const string& name){
 // Encode (x,y) by x+3*y. The complement generator acts by (-x+y,-y).
 return affine_semidirect(Field{9},6,name,[](uint32_t exponent,uint32_t label){
  int x=label%3;
  int y=label/3;
  for(uint32_t step=0;step<exponent;step++){
   x=(3-x+y)%3;
   y=(3-y)%3;
  }
  return x+3*y;
 });
}
inline Group alternating(int d,const string&label){
 vector<Elements>permutations;Elements p(d);iota(p.begin(),p.end(),0);
 do{int parity=0;for(int i=0;i<d;i++)for(int j=i+1;j<d;j++)parity^=p[i]>p[j];if(!parity)permutations.push_back(p);}while(next_permutation(p.begin(),p.end()));
 map<Elements,uint32_t>index;for(uint32_t i=0;i<permutations.size();i++)index[permutations[i]]=i;
 Group g;g.name="A"+to_string(d)+"_"+label;g.parameter=d;g.order=permutations.size();g.table.resize(size_t(g.order)*g.order);
 for(uint32_t a=0;a<g.order;a++)for(uint32_t b=0;b<g.order;b++){Elements v(d);for(int i=0;i<d;i++)v[i]=permutations[a][permutations[b][i]];g.table[size_t(a)*g.order+b]=index.at(v);}
 iota(p.begin(),p.end(),0);Elements cycle;
 if(label=="2A"){swap(p[0],p[1]);swap(p[2],p[3]);}
 else{if(label=="3A")cycle={0,1,2};else if(label=="5A")cycle={0,1,2,3,4};else if(label=="5B")cycle={0,2,4,1,3};else throw runtime_error("unknown alternating class");for(size_t i=0;i<cycle.size();i++)p[cycle[i]]=cycle[(i+1)%cycle.size()];}
 g.finish(index.at(p));return g;
}
inline Group sl2(int p){
 using Matrix=array<int,4>;vector<Matrix>matrices{{1,0,0,1}};
 for(int a=0;a<p;a++)for(int b=0;b<p;b++)for(int c=0;c<p;c++)for(int d=0;d<p;d++)if((a*d-b*c+p*p)%p==1&&Matrix{a,b,c,d}!=matrices[0])matrices.push_back({a,b,c,d});
 map<Matrix,uint32_t>index;for(uint32_t i=0;i<matrices.size();i++)index[matrices[i]]=i;
 Group g;g.name="SL2_"+to_string(p)+"_U";g.parameter=p;g.order=matrices.size();g.table.resize(size_t(g.order)*g.order);
 for(uint32_t i=0;i<g.order;i++)for(uint32_t j=0;j<g.order;j++){auto a=matrices[i],b=matrices[j];Matrix c{(a[0]*b[0]+a[1]*b[2])%p,(a[0]*b[1]+a[1]*b[3])%p,(a[2]*b[0]+a[3]*b[2])%p,(a[2]*b[1]+a[3]*b[3])%p};g.table[size_t(i)*g.order+j]=index.at(c);}
 g.finish(index.at({1,1,0,1}));return g;
}
inline Group generalized_dihedral(const vector<int>&moduli,const string&name){
 if(moduli.empty())throw runtime_error("GDih requires at least one cyclic factor");
 uint64_t q=1;
 for(int m:moduli){
  if(m<2)throw runtime_error("GDih cyclic factors must be integers >= 2");
  if(q>uint64_t(numeric_limits<int>::max()/2)/unsigned(m))throw runtime_error("GDih group order exceeds supported integer range");
  q*=unsigned(m);
 }
 Group g;g.name=name;g.parameter=int(q);g.order=uint32_t(2*q);
 if(size_t(g.order)>numeric_limits<size_t>::max()/g.order/sizeof(uint32_t))throw runtime_error("GDih multiplication table exceeds addressable size");
 size_t cells=size_t(g.order)*g.order;check_resources(uint64_t(cells)*sizeof(uint32_t));g.table.resize(cells);
 // Mixed-radix coordinates retain the old p^rank element numbering exactly.
 auto add=[&](uint32_t a,uint32_t b,int sign){uint64_t result=0,power=1;for(int m:moduli){
  int64_t digit=(int64_t(a%unsigned(m))+sign*int64_t(b%unsigned(m))+m)%m;
  result+=uint64_t(digit)*power;a/=unsigned(m);b/=unsigned(m);power*=unsigned(m);
 }return uint32_t(result);};
 for(uint32_t a=0;a<g.order;a++){
  check_resources();
  for(uint32_t b=0;b<g.order;b++)g.table[size_t(a)*g.order+b]=add(a%q,b%q,a/q?-1:1)+q*((a/q)^(b/q));
 }
 g.finish(uint32_t(q));
 // For odd |A| this is one conjugacy class. For even |A| select the entire
 // reflection coset, consistently with the ordinary even-dihedral adapter.
 g.letters.resize(size_t(q));iota(g.letters.begin(),g.letters.end(),uint32_t(q));return g;
}
inline Group generalized_dihedral(int p,int rank){
 if(rank<1)throw runtime_error("GDih requires at least one cyclic factor");
 string name="GDih"+to_string(p);for(int i=1;i<rank;i++)name+="x"+to_string(p);
 return generalized_dihedral(vector<int>(size_t(rank),p),name);
}
inline Group generalized_dihedral(const string&name){
 if(!regex_match(name,regex("GDih[0-9]+(x[0-9]+)*")))throw runtime_error("invalid generalized-dihedral instance; use GDihN or GDihNxM... with factors >= 2");
 vector<int>moduli;size_t begin=4;
 while(begin<name.size()){
  size_t end=name.find('x',begin);if(end==string::npos)end=name.size();
  uint64_t m;
  try{m=stoull(name.substr(begin,end-begin));}catch(const exception&){throw runtime_error("GDih cyclic factor exceeds supported integer range");}
  if(m>uint64_t(numeric_limits<int>::max()/2))throw runtime_error("GDih cyclic factor exceeds supported integer range");
  moduli.push_back(int(m));begin=end+1;
 }
 return generalized_dihedral(moduli,name);
}
inline const vector<string>&names(){static const vector<string>out={
 "A4_3A","A5_2A","A5_3A","A5_5A","A5_5B",
 "Aff5_T2","Aff7_T2","Aff7_T3","Aff11_T2","Aff11_T3","Aff11_T5","Aff11_T7",
 "Aff13_T2","Aff13_T3","Aff13_T4","Aff13_T5","Aff13_T6","Aff8_Ta","Aff9_Ti","Aff9_T1i",
 "Aff17_T2","Aff17_T3","Aff17_T4","Aff19_T2","Aff19_T4","Aff19_T7","Aff19_T8",
 "Aff29_T12","Aff29_T7","Aff31_T15","Aff31_T2","Aff31_T5","Aff37_T10","Aff37_T6","Aff43_T6",
 "GDih3x3","GDih3x3x3","GDih5x5","GDih5x7","GDih7x7","GDih3x5","GDih3x7","SL2_3_U","SL2_5_U","SL2_7_U"};return out;}
// Arbitrary rack given as a group multiplication table (identity 0) and a
// conjugation-closed set of letters: "name\norder\n<table rows>\nA letters...".
// Large groups: "name PERM degree\nA\n" then A letters, each as degree images
// (0-based); the group is generated by the letters and never tabulated.
inline Group from_perm_file(istream&in,Group g){
 uint64_t degree=0,size=0;if(!(in>>degree>>size)||degree<1||degree>256||size<1)throw runtime_error("rack file: bad PERM header (degree <= 256)");
 g.degree=int(degree);g.slots.assign(1024,UINT32_MAX);
 vector<uint8_t>p(degree);iota(p.begin(),p.end(),0);g.add_perm(p.data());
 vector<vector<uint8_t>>generators(size,vector<uint8_t>(degree));
 for(auto&x:generators){vector<uint8_t>seen(degree);for(auto&v:x){uint64_t value;if(!(in>>value)||value>=degree||seen[value])throw runtime_error("rack file: letter is not a permutation");seen[value]=1;v=uint8_t(value);}}
 for(uint32_t i=0;i<g.order;i++){
  if((i&65535)==0)check_resources(uint64_t(g.order)*(degree+16));
  vector<uint8_t>x(g.perms.begin()+size_t(i)*degree,g.perms.begin()+size_t(i+1)*degree);
  for(auto&y:generators){for(size_t j=0;j<degree;j++)p[j]=y[x[j]];g.add_perm(p.data());}
 }
 for(auto&x:generators)g.letters.push_back(g.find_perm(x.data()));
 g.file_letters=g.letters;sort(g.letters.begin(),g.letters.end());if(adjacent_find(g.letters.begin(),g.letters.end())!=g.letters.end())throw runtime_error("rack file: repeated letter");
 g.inverse.resize(g.order);
 for(uint32_t i=0;i<g.order;i++){for(size_t j=0;j<degree;j++)p[g.perms[size_t(i)*degree+j]]=uint8_t(j);g.inverse[i]=g.find_perm(p.data());}
 for(auto a:g.letters)for(auto b:g.letters)if(!binary_search(g.letters.begin(),g.letters.end(),g.conjugate(b,a)))throw runtime_error("rack file: letters are not closed under conjugation");
 g.parameter=int(size);return g;
}
inline Group from_file(const string&path){
 ifstream in(path);if(!in)throw runtime_error("cannot open rack file "+path);
 Group g;string head;uint64_t order=0;if(!(in>>g.name>>head))throw runtime_error("rack file: bad header");
 if(!regex_match(g.name,regex("[A-Za-z0-9_.-]+")))throw runtime_error("rack file: name must match [A-Za-z0-9_.-]+");
 if(head=="PERM")return from_perm_file(in,move(g));
 try{order=stoull(head);}catch(const exception&){order=0;}
 if(order<1||order>65536)throw runtime_error("rack file: bad header (name, group order <= 65536, or PERM)");
 g.order=uint32_t(order);g.table.resize(size_t(order)*order);
 for(auto&x:g.table){uint64_t v;if(!(in>>v)||v>=order)throw runtime_error("rack file: bad multiplication table");x=uint32_t(v);}
 uint64_t size=0;if(!(in>>size)||size<1||size>order)throw runtime_error("rack file: bad alphabet size");
 g.letters.resize(size);for(auto&x:g.letters){uint64_t v;if(!(in>>v)||v>=order)throw runtime_error("rack file: bad letter");x=uint32_t(v);}
 Elements rack;string tag;
 if(in>>tag){if(tag!="RACK")throw runtime_error("rack file: unexpected token "+tag);rack.resize(size*size);for(auto&x:rack){uint64_t v;if(!(in>>v)||v>=size)throw runtime_error("rack file: bad RACK table");x=uint32_t(v);}}
 g.file_letters=g.letters;if(rack.empty()){sort(g.letters.begin(),g.letters.end());if(adjacent_find(g.letters.begin(),g.letters.end())!=g.letters.end())throw runtime_error("rack file: repeated letter");}
 g.parameter=int(size);auto chosen=g.letters;g.finish(chosen[0]);g.letters=chosen;
 if(order<=256)for(uint32_t a=0;a<order;a++)for(uint32_t b=0;b<order;b++)for(uint32_t c=0;c<order;c++)if(g.mul(g.mul(a,b),c)!=g.mul(a,g.mul(b,c)))throw runtime_error("rack file: table is not associative");
 if(!rack.empty()){
  for(size_t b=0;b<size;b++)for(size_t a=0;a<size;a++)if(g.letters[rack[b*size+a]]!=g.mul(g.mul(g.inverse[g.letters[b]],g.letters[a]),g.letters[b]))throw runtime_error("rack file: RACK table does not match conjugation of the letters");
  g.rack_table=move(rack);return g;
 }
 for(auto a:g.letters)for(uint32_t h=0;h<order;h++)if(!binary_search(g.letters.begin(),g.letters.end(),g.conjugate(h,a)))throw runtime_error("rack file: letters are not closed under conjugation");
 return g;
}
inline Group build(const string&name){
 if(name.rfind("file:",0)==0)return from_file(name.substr(5));
 // Accept these instances directly without requiring workbook catalog entries.
 if(name=="Aff9_J6")return affine9_jordan6(name);
 if(name=="Aff9_T2")return affine_multiplier(Cyclic9{},2,name);
 if(name=="Aff9_T5")return affine_multiplier(Cyclic9{},5,name);
 // In F_9, (1+i)^(-1)=2+i, encoded as 2+3.
 if(name=="Aff9_T1iInv")return affine(9,5,name);
 if(name.rfind("GDih",0)==0)return generalized_dihedral(name);
 if(find(names().begin(),names().end(),name)==names().end())throw runtime_error("unknown instance "+name+"; use --list-instances");
 smatch match;
 if(regex_match(name,match,regex("A([45])_([235][AB])")))return alternating(stoi(match[1]),match[2]);
 if(regex_match(name,match,regex("Aff([0-9]+)_T([0-9]+)")))return affine(stoi(match[1]),stoi(match[2]),name);
 if(name=="Aff8_Ta")return affine(8,2,name);
 if(name=="Aff9_Ti")return affine(9,3,name);
 if(name=="Aff9_T1i")return affine(9,4,name);
 if(regex_match(name,match,regex("SL2_([357])_U")))return sl2(stoi(match[1]));
 throw runtime_error("instance adapter missing");
}
// Ambient element -> local index (UINT32_MAX when absent): dense, identity or hashed.
struct SparseIndex {
 bool identity=false;vector<uint32_t>dense;unordered_map<uint32_t,uint32_t>sparse;
 void assign(size_t n,uint32_t v){dense.assign(n,v);}
 uint32_t get(uint32_t x)const{if(identity)return x;if(!dense.empty())return x<dense.size()?dense[x]:UINT32_MAX;auto it=sparse.find(x);return it==sparse.end()?UINT32_MAX:it->second;}
 void set(uint32_t x,uint32_t v){if(!dense.empty())dense[x]=v;else sparse[x]=v;}
 uint32_t operator[](uint32_t x)const{return get(x);}
 int32_t at(uint32_t x)const{auto v=get(x);return v==UINT32_MAX?-1:int32_t(v);}
};
struct Subgroup {Elements members,generators;cpp_int mobius=0;uint32_t component=0;SparseIndex to_component;};
struct Component {
 SparseIndex parent_to_local;
 Elements members,table,inverse,letters;
 vector<Elements>automorphisms,sector_automorphisms;
 cpp_int coefficient=0;
};
struct Instance {
 Group ambient;vector<Subgroup>subgroups;vector<Component>components;uint32_t main_component=0;uint64_t digest=1469598103934665603ull;
 void build_large();
 // Rack files: add the automorphisms of the grading group that permute the letters,
 // beyond inner conjugation (the tuned catalogue families use their normalizers the
 // same way). Exhaustive search over images of a generating set of letters; if it or
 // the result gets too large, only inner symmetries are kept.
 void add_outer(Component&c,map<Elements,uint32_t>&actions){
  const auto&L=ambient.letters;const uint32_t N=ambient.order,A=L.size();const size_t inner=c.automorphisms.size();
  if(A<2||inner>=2048)return;
  unordered_map<uint32_t,uint32_t>orders;
  auto ord=[&](uint32_t g){auto it=orders.find(g);if(it!=orders.end())return it->second;uint32_t x=g,k=1;while(x!=0&&k<=N){x=ambient.mul(x,g);k++;}return orders[g]=k;};
  vector<uint32_t>fixing(A);for(uint32_t a=0;a<A;a++)for(uint32_t b=0;b<A;b++)fixing[a]+=ambient.conjugate(L[b],L[a])==L[a];
  Elements gens;Elements closure{0};
  for(uint32_t a=0;a<A&&closure.size()<N;a++)if(!binary_search(closure.begin(),closure.end(),L[a])){gens.push_back(a);Elements e;for(auto x:gens)e.push_back(L[x]);closure=generated(ambient,e);}
  const size_t r=gens.size();vector<uint32_t>img(r);vector<uint8_t>used(A);uint64_t nodes=0,leaves=0;bool aborted=false;
  vector<uint32_t>phi(N),queue;vector<uint8_t>hit(N);
  function<void(size_t)>search=[&](size_t i){
   if(aborted)return;if(++nodes>2000000){aborted=true;return;}
   if(i==r){
    if(++leaves>100000){aborted=true;return;}
    fill(phi.begin(),phi.end(),UINT32_MAX);fill(hit.begin(),hit.end(),0);phi[0]=0;hit[0]=1;queue.assign(1,0);
    for(size_t q=0;q<queue.size();q++){auto h=queue[q];for(size_t j=0;j<r;j++){auto x=ambient.mul(h,L[gens[j]]),y=ambient.mul(phi[h],L[img[j]]);
     if(phi[x]==UINT32_MAX){if(hit[y])return;phi[x]=y;hit[y]=1;queue.push_back(x);}else if(phi[x]!=y)return;}}
    if(queue.size()!=N)return;
    Elements sectors(c.members.size()),action;
    for(uint32_t i2=0;i2<c.members.size();i2++)sectors[i2]=c.parent_to_local[phi[c.members[i2]]];
    for(auto a:c.letters){auto b=lower_bound(c.letters.begin(),c.letters.end(),sectors[a]);if(b==c.letters.end()||*b!=sectors[a])return;action.push_back(b-c.letters.begin());}
    if(!actions.count(action)){actions[action]=c.automorphisms.size();c.automorphisms.push_back(move(action));c.sector_automorphisms.push_back(move(sectors));if(c.automorphisms.size()>2048)aborted=true;}
    return;
   }
   auto g=gens[i];
   for(uint32_t b=0;b<A;b++){
    if(used[b]||ord(L[b])!=ord(L[g])||fixing[b]!=fixing[g])continue;
    bool ok=true;for(size_t j=0;j<i&&ok;j++)ok=ord(ambient.mul(L[gens[j]],L[g]))==ord(ambient.mul(L[img[j]],L[b]));
    if(!ok)continue;used[b]=1;img[i]=b;search(i+1);used[b]=0;if(aborted)return;
   }
  };
  search(0);
  if(aborted){
   for(size_t i=inner;i<c.automorphisms.size();i++)actions.erase(c.automorphisms[i]);
   c.automorphisms.resize(inner);c.sector_automorphisms.resize(inner);return;
  }
  if(c.automorphisms.size()>inner){digest^=0x6f75746572ull+c.automorphisms.size();digest*=1099511628211ull;}
 }
 explicit Instance(const string&name):ambient(build(name)){
  if(ambient.table.empty()){build_large();return;}
  for(auto value:ambient.table){digest^=value;digest*=1099511628211ull;}for(auto value:ambient.letters){digest^=value;digest*=1099511628211ull;}
  for(auto value:ambient.rack_table){digest^=value+1;digest*=1099511628211ull;}
  if(!ambient.rack_table.empty()&&!finite_main_only)throw runtime_error("explicit (non-faithful) racks support Hur only (--space whole)");
  if(generated(ambient,ambient.letters).size()!=ambient.order)throw runtime_error("selected class does not generate the stated group");
  map<Elements,uint32_t>index;subgroups.push_back({{0},{}});index[{0}]=0;
  if(finite_main_only){Elements all(ambient.order);iota(all.begin(),all.end(),0);if(ambient.order>1)subgroups.push_back({move(all),ambient.letters});}
  else for(size_t i=0;i<subgroups.size();i++){
   auto members=subgroups[i].members,generators=subgroups[i].generators;
   for(auto a:ambient.letters)if(!binary_search(members.begin(),members.end(),a)){
    check_resources();auto next=generators;next.push_back(a);auto closure=generated(ambient,next);
    if(!index.count(closure)){index[closure]=subgroups.size();subgroups.push_back({move(closure),move(next)});if(subgroups.size()>65536)throw runtime_error("too many class-generated subgroups");}
   }
  }
  vector<uint32_t>order(subgroups.size());iota(order.begin(),order.end(),0);sort(order.begin(),order.end(),[&](auto a,auto b){return subgroups[a].members.size()>subgroups[b].members.size();});
  subgroups[order[0]].mobius=1;
  for(size_t j=1;j<order.size();j++){auto&h=subgroups[order[j]];for(size_t i=0;i<j;i++){auto&k=subgroups[order[i]];if(includes(k.members.begin(),k.members.end(),h.members.begin(),h.members.end()))h.mobius-=k.mobius;}}
  map<Elements,uint32_t>representatives;
  for(auto&h:subgroups){
   if(h.members.size()==1)continue;Elements canonical=h.members;uint32_t transporter=0;
   for(uint32_t t=1;t<ambient.order;t++){Elements v;for(auto a:h.members)v.push_back(ambient.conjugate(t,a));sort(v.begin(),v.end());if(v<canonical){canonical=move(v);transporter=t;}}
   auto found=representatives.find(canonical);uint32_t id;
   if(found==representatives.end()){
    id=components.size();representatives[canonical]=id;Component c;c.members=canonical;c.parent_to_local.assign(ambient.order,UINT32_MAX);
    for(uint32_t i=0;i<c.members.size();i++)c.parent_to_local.set(c.members[i],i);
    auto size=c.members.size();c.table.resize(size*size);c.inverse.resize(size);
    for(uint32_t i=0;i<size;i++){c.inverse[i]=c.parent_to_local[ambient.inverse[c.members[i]]];for(uint32_t j=0;j<size;j++)c.table[size_t(i)*size+j]=c.parent_to_local[ambient.mul(c.members[i],c.members[j])];}
    for(auto a:ambient.letters)if(c.parent_to_local[a]!=UINT32_MAX)c.letters.push_back(c.parent_to_local[a]);
    map<Elements,uint32_t>actions;
    // Explicit racks: conjugation need not act on the letters, so use no symmetry.
    if(!ambient.rack_table.empty()){Elements id(c.letters.size()),sectors(c.members.size());iota(id.begin(),id.end(),0);iota(sectors.begin(),sectors.end(),0);c.automorphisms.push_back(move(id));c.sector_automorphisms.push_back(move(sectors));}
    else for(uint32_t t=0;t<ambient.order;t++){
     Elements sectors;bool closed=true;for(auto a:c.members){auto b=c.parent_to_local[ambient.conjugate(t,a)];if(b==UINT32_MAX){closed=false;break;}sectors.push_back(b);}if(!closed)continue;
     Elements action;for(auto a:c.letters){auto b=lower_bound(c.letters.begin(),c.letters.end(),sectors[a]);if(b==c.letters.end()||*b!=sectors[a])throw runtime_error("normalizer left selected class intersection");action.push_back(b-c.letters.begin());}
     if(!actions.count(action)){actions[action]=c.automorphisms.size();c.automorphisms.push_back(move(action));c.sector_automorphisms.push_back(move(sectors));}
    }
    if(ambient.rack_table.empty()&&!ambient.file_letters.empty()&&size==ambient.order)add_outer(c,actions);
    components.push_back(move(c));
   }else id=found->second;
   h.component=id;h.to_component.assign(ambient.order,UINT32_MAX);auto&c=components[id];for(auto a:h.members)h.to_component.set(a,c.parent_to_local[ambient.conjugate(transporter,a)]);c.coefficient+=h.mobius;
   if(h.members.size()==ambient.order)main_component=id;
  }
 }
};
// Large-group construction: subgroups are keyed by their letter sets (a
// class-generated subgroup is generated by the letters it contains),
// conjugacy classes of subgroups come from orbits under conjugation by
// letters, and no |G|-sized loop runs per subgroup. Symmetry reduction is
// limited to the identity.
inline void Instance::build_large(){
 const auto&L=ambient.letters;uint32_t A=L.size();
 digest^=ambient.order;digest*=1099511628211ull;digest^=ambient.degree;digest*=1099511628211ull;
 for(auto a:L)for(int j=0;j<ambient.degree;j++){digest^=ambient.perms[size_t(a)*ambient.degree+j];digest*=1099511628211ull;}
 unordered_map<uint32_t,uint32_t>position;for(uint32_t i=0;i<A;i++)position[L[i]]=i;
 vector<vector<uint32_t>>conj(A,vector<uint32_t>(A));
 for(uint32_t b=0;b<A;b++)for(uint32_t a=0;a<A;a++){auto it=position.find(ambient.conjugate(L[b],L[a]));if(it==position.end())throw runtime_error("letters are not closed under conjugation");conj[b][a]=it->second;}
 // Subrack generated by a closed set plus one letter: only pairs involving new letters are needed.
 auto close=[&](const vector<uint32_t>&closed,uint32_t a){vector<uint8_t>in(A);for(auto x:closed)in[x]=1;
  vector<uint32_t>s=closed;size_t first=s.size();in[a]=1;s.push_back(a);
  for(size_t i=first;i<s.size();i++)for(size_t j=0;j<=i;j++)for(auto c:{conj[s[j]][s[i]],conj[s[i]][s[j]]})if(!in[c]){in[c]=1;s.push_back(c);}
  sort(s.begin(),s.end());return s;};
 Elements all(ambient.order);iota(all.begin(),all.end(),0);
 vector<vector<uint32_t>>lsets{{}};map<vector<uint32_t>,uint32_t>by_letters{{{},0}};set<vector<uint32_t>>tried;
 subgroups.push_back({{0},{}});
 if(finite_main_only&&ambient.order>1){vector<uint32_t>every(A);iota(every.begin(),every.end(),0);by_letters[every]=1;lsets.push_back(every);subgroups.push_back({all,ambient.letters});}
 else for(size_t i=0;i<subgroups.size();i++){
  auto lset=lsets[i];auto generators=subgroups[i].generators;
  for(uint32_t a=0;a<A;a++)if(!binary_search(lset.begin(),lset.end(),a)){
   check_resources();auto key=close(lset,a);
   if(by_letters.count(key)||!tried.insert(key).second)continue;
   auto next=generators;next.push_back(L[a]);
   Elements closure=key.size()==A?all:generated(ambient,next);
   vector<uint32_t>letters_in;for(uint32_t x=0;x<A;x++)if(binary_search(closure.begin(),closure.end(),L[x]))letters_in.push_back(x);
   if(!by_letters.count(letters_in)){by_letters[letters_in]=subgroups.size();lsets.push_back(letters_in);subgroups.push_back({move(closure),move(next)});if(subgroups.size()>65536)throw runtime_error("too many class-generated subgroups");}
  }
 }
 if(subgroups.back().members.size()!=ambient.order&&none_of(subgroups.begin(),subgroups.end(),[&](auto&h){return h.members.size()==ambient.order;}))throw runtime_error("selected class does not generate the stated group");
 vector<uint32_t>order(subgroups.size());iota(order.begin(),order.end(),0);stable_sort(order.begin(),order.end(),[&](auto a,auto b){return subgroups[a].members.size()>subgroups[b].members.size();});
 subgroups[order[0]].mobius=1;
 for(size_t j=1;j<order.size();j++){auto&h=subgroups[order[j]];auto&lh=lsets[order[j]];for(size_t i=0;i<j;i++){auto&lk=lsets[order[i]];if(includes(lk.begin(),lk.end(),lh.begin(),lh.end()))h.mobius-=subgroups[order[i]].mobius;}}
 vector<int32_t>orbit(subgroups.size(),-1);vector<uint32_t>transporter(subgroups.size(),0);
 for(uint32_t r=0;r<subgroups.size();r++){
  if(subgroups[r].members.size()==1||orbit[r]>=0)continue;
  uint32_t id=components.size();orbit[r]=id;vector<uint32_t>queue{r};
  for(size_t q=0;q<queue.size();q++){auto h=queue[q];for(uint32_t b=0;b<A;b++){
   vector<uint32_t>image;for(auto x:lsets[h])image.push_back(conj[b][x]);sort(image.begin(),image.end());
   auto t=by_letters.at(image);if(orbit[t]<0){orbit[t]=id;transporter[t]=ambient.mul(transporter[h],ambient.inverse[L[b]]);queue.push_back(t);}}}
  Component c;c.members=subgroups[r].members;auto size=c.members.size();
  if(size==ambient.order)c.parent_to_local.identity=true;else{c.parent_to_local.sparse.reserve(size);for(uint32_t i=0;i<size;i++)c.parent_to_local.set(c.members[i],i);}
  c.inverse.resize(size);for(uint32_t i=0;i<size;i++)c.inverse[i]=c.parent_to_local[ambient.inverse[c.members[i]]];
  for(auto a:L)if(c.parent_to_local[a]!=UINT32_MAX)c.letters.push_back(c.parent_to_local[a]);
  Elements identity(c.letters.size());iota(identity.begin(),identity.end(),0);c.automorphisms.push_back(identity);
  Elements sectors(size);iota(sectors.begin(),sectors.end(),0);c.sector_automorphisms.push_back(move(sectors));
  components.push_back(move(c));
 }
 for(uint32_t i=0;i<subgroups.size();i++){
  auto&h=subgroups[i];if(h.members.size()==1)continue;h.component=orbit[i];auto&c=components[h.component];
  if(h.members.size()==ambient.order){h.to_component.identity=true;main_component=h.component;}
  else{h.to_component.sparse.reserve(h.members.size());for(auto a:h.members)h.to_component.set(a,c.parent_to_local[ambient.conjugate(transporter[i],a)]);}
  c.coefficient+=h.mobius;
 }
}
} // namespace finite_groups
