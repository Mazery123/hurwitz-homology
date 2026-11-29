#pragma once
#include "reduced.hpp"
namespace staircase {
struct Label {vector<int>weight,partition;bool maximal=false;};
struct Query {uint64_t lower=0,upper=0;bool exact=true;string reason;};
struct RankRecord {Mask stage;int direction,h;vector<int>weight;uint64_t source,target,rank;};
struct Models {
 const vector<Gen>&gs;Field f;vector<int>blocks,shifts,order;int W,H;vector<Label>labels;vector<uint32_t>chosen;
 map<tuple<int,int,int,vector<int>>,Reduced>pairs;
 map<pair<Mask,vector<int>>,Reduced>low_models;
 map<pair<int,vector<int>>,vector<uint32_t>>homology_index;
 function<bool(int,int,int,const vector<int>&,Reduced&)>read_pair;
 function<void(int,int,int,const vector<int>&,const Reduced&,const Reduced&)>write_pair;
 function<bool(Mask,int,const vector<int>&,Reduced&)>read_low_stage;
 function<void(Mask,int,const vector<int>&,const Reduced&,const Reduced&)>write_low_stage;
 map<tuple<Mask,int,vector<int>>,Query>answers;
 uint64_t rank_jobs=0,path_queries=0;
 uint64_t peak_raw_cells=0,peak_reduced_cells=0,peak_coefficients=0,total_cancellations=0;
 vector<RankRecord>ranks;
 bool explicit_cones=getenv("HUR_EXPLICIT_CONES")!=nullptr;
 Query cone_homology(const Reduced&r,int h,const vector<int>&w,Mask directions){
  r.verify(shifts);uint64_t dimension=0;for(auto&c:r.cells)if(c.h==h)dimension++;
  auto boundary_rank=[&](int degree){
   vector<uint32_t>source,target;vector<int32_t>rows(r.cells.size(),-1);
   for(uint32_t i=0;i<r.cells.size();i++){if(r.cells[i].h==degree)source.push_back(i);if(r.cells[i].h==degree-1){rows[i]=target.size();target.push_back(i);}}
   if(source.empty()||target.empty())return uint64_t(0);
   vector<vector<Entry>>matrix(target.size());
   for(uint32_t col=0;col<source.size();col++)for(auto&[row,p]:r.columns[source[col]]){if(rows[row]<0)throw runtime_error("cone boundary has wrong degree");if(p.size()!=1||p.begin()->first!=0)throw runtime_error("cone still contains a formal operation");matrix[rows[row]].push_back({col,p.begin()->second});}
   vector<uint32_t>ids(target.size());iota(ids.begin(),ids.end(),0);Echelon e(f,source.size());e.eliminate(matrix,ids,"explicit cone boundary rank");rank_jobs++;return uint64_t(e.rows.size());
  };
  auto outgoing=boundary_rank(h),incoming=boundary_rank(h+1);if(outgoing+incoming>dimension)throw runtime_error("invalid cone boundary ranks");
  if(auto root=getenv("HUR_CONE_EXPORT_DIR")){
   filesystem::create_directories(root);string name="cone_mask"+to_string(directions)+"_h"+to_string(h);for(int x:w)name+="_"+to_string(x);ofstream out(filesystem::path(root)/(name+".json"));
   out<<"{\"prime\":"<<f.p<<",\"directions_mask\":"<<directions<<",\"j\":"<<__builtin_popcountll(directions)<<",\"A\":";int shift=0;for(size_t a=0;a<shifts.size();a++)if(directions&(Mask(1)<<a))shift+=shifts[a];out<<shift<<",\"actual_multidegree\":[";for(size_t a=0;a<w.size();a++){if(a)out<<',';out<<w[a];}out<<"],\"actual_m\":"<<Reduced::sum(w)<<",\"actual_h\":"<<h<<",\"normalized_n\":"<<Reduced::sum(w)-shift<<",\"normalized_i\":"<<h-__builtin_popcountll(directions)<<",\"chain_dimension_h\":"<<dimension<<",\"rank_d_h\":"<<outgoing<<",\"rank_d_h_plus_1\":"<<incoming<<",\"betti\":"<<dimension-outgoing-incoming<<",\"highest_chain_degree_is_incoming_only\":true,\"cell_h\":[";
   for(size_t i=0;i<r.cells.size();i++){if(i)out<<',';out<<r.cells[i].h;}out<<"],\"boundary_columns\":[";
   for(size_t c=0;c<r.columns.size();c++){if(c)out<<',';out<<'[';bool first=true;for(auto&[row,p]:r.columns[c])for(auto [mask,value]:p){if(mask)throw runtime_error("uninstantiated cone operation in export");if(!first)out<<',';first=false;out<<'['<<row<<','<<value<<']';}out<<']';}out<<"]}\n";if(!out)throw runtime_error("cone export failed");
  }
  return {dimension-outgoing-incoming,dimension-outgoing-incoming,true,"explicit_cone_boundary_ranks"};
 }
 Query explicit_many(const vector<int>&active,int h,const vector<int>&w){
  auto r=initial_many(active,h,window(w,active,active.size()));Mask directions=0;for(auto a:active)directions|=Mask(1)<<a;
  for(size_t i=0;i<active.size();i++){
   vector<int>remaining(active.begin()+i+1,active.end());auto allowed=window(w,remaining,remaining.size());
   auto next=r.quotient(active[i],shifts,W,h+1,&allowed);next.verify(shifts);
   if(i+1<active.size())next.reduce(shifts);r=move(next);
  }
  return cone_homology(r,h,w,directions);
 }
 explicit Models(const vector<Gen>&g,Field ff,vector<int>b,vector<int>a,vector<int>o,int w,int h):gs(g),f(ff),blocks(move(b)),shifts(move(a)),order(move(o)),W(w),H(h){
  int vertices=accumulate(blocks.begin(),blocks.end(),0),first=0,letter=0;vector<pair<int,int>>edges;vector<int>colors;
  for(size_t b=0;b<blocks.size();b++){chosen.push_back(letter);for(int x=first;x<first+blocks[b];x++)for(int y=x+1;y<first+blocks[b];y++){edges.push_back({x,y});colors.push_back(b);letter++;}first+=blocks[b];}
  check_resources(uint64_t(gs.size())*(sizeof(Label)+uint64_t(vertices+blocks.size())*sizeof(int)+40));labels.resize(gs.size());
  auto root=[](const vector<int>&p,int a){while(p[a]!=a)a=p[a];return a;};
  for(uint32_t id=0;id<gs.size();id++){
   Label value;bool set=false;value.weight.assign(blocks.size(),0);value.partition.resize(vertices);iota(value.partition.begin(),value.partition.end(),0);
   if(!id)set=true;
   for(auto term:gs[id].d)if(term.residue){
    if(term.target>=id)throw runtime_error("Young label differential is not triangular");auto l=labels[term.target];int length=gs[id].w-gs[term.target].w;if(length<=0||gs[id].p!=gs[term.target].p+1||term.residue>=f.p)throw runtime_error("Young source is not a minimal graded free resolution");auto word=term.word;
    for(int k=0;k<length;k++){auto a=word%alphabet;word/=alphabet;auto [x,y]=edges.at(a);l.weight[colors[a]]++;int u=root(l.partition,x),v=root(l.partition,y);if(u!=v){auto lo=min(u,v),hi=max(u,v);for(auto&z:l.partition)if(z==hi)z=lo;}}
    if(word)throw runtime_error("Young label word length mismatch");
    if(!set){value=move(l);set=true;}else if(value.weight!=l.weight||value.partition!=l.partition)throw runtime_error("resolution basis mixes Young supports or color degrees");
   }
   if(!set||Reduced::sum(value.weight)!=gs[id].w)throw runtime_error("invalid homogeneous Young generator");
   first=0;value.maximal=true;for(int size:blocks){for(int x=first+1;x<first+size;x++)if(value.partition[x]!=value.partition[first])value.maximal=false;first+=size;}labels[id]=move(value);if(labels[id].maximal)homology_index[{gs[id].w-gs[id].p,labels[id].weight}].push_back(id);
  }
 }
 vector<uint32_t>basis(int h,const vector<int>&w)const{
  vector<uint32_t>out;if(h<0||Reduced::sum(w)>W||any_of(w.begin(),w.end(),[](int x){return x<0;}))return out;
  auto it=homology_index.find({h,w});return it==homology_index.end()?out:it->second;
 }
 // Evaluate a fixed cobar word on the sparse comparison inclusion. Only
 // paths in resolution differentials are followed; no bar bases are built.
 vector<Entry>path(uint32_t source,const vector<pair<uint64_t,int>>&pattern){
  map<uint32_t,uint32_t>active{{source,1}};
  for(auto [word,length]:pattern){map<uint32_t,uint32_t>next;for(auto [id,c]:active)for(auto t:gs[id].d)if(gs[id].w-gs[t.target].w==length&&t.word==word){auto&v=next[t.target];v=f.add(v,f.mul(c,t.residue));}active=move(next);if(active.empty())break;}
  vector<Entry>out;for(auto [id,c]:active)if(c)out.push_back({id,c});path_queries++;return out;
 }
 vector<Entry>square(uint32_t id,int a){vector<pair<uint64_t,int>>p(shifts[a],{chosen[a],1});return path(id,p);}
 vector<Entry>braid(uint32_t id,int a,int b){
  vector<uint32_t>w(shifts[a],chosen[a]);w.insert(w.end(),shifts[b],chosen[b]);map<uint32_t,uint32_t>out;
  // The geometric homotopy: move the entire second block to the left by
  // adjacent positive braid crossings. Cross-color rack actions are trivial.
  for(int k=0;k<shifts[b];k++)for(int p=shifts[a]+k-1;p>=k;p--){
   vector<pair<uint64_t,int>>pattern;for(size_t i=0;i<w.size();i++){if(int(i)==p){pattern.push_back({uint64_t(w[i])*alphabet+w[i+1],2});i++;}else pattern.push_back({w[i],1});}
   // In the ordinary bar-dual sign convention, splitting block p+1
   // has sign (-1)^(p+1). This makes dH = U_a U_b - U_b U_a.
   for(auto x:path(id,pattern)){auto z=(p%2==0)?f.sub(0,x.value):uint32_t(x.value);out[x.col]=f.add(out[x.col],z);}swap(w[p],w[p+1]);
  }
  vector<Entry>v;for(auto [i,c]:out)if(c)v.push_back({i,c});return v;
 }
 uint64_t rank(const vector<uint32_t>&source,const vector<uint32_t>&target,int a){
  if(source.empty()||target.empty())return 0;vector<int32_t>local(gs.size(),-1);for(uint32_t i=0;i<source.size();i++)local[source[i]]=i;
  vector<vector<Entry>>matrix(target.size());for(uint32_t r=0;r<target.size();r++)for(auto x:square(target[r],a))if(local[x.col]>=0)matrix[r].push_back({uint32_t(local[x.col]),x.value});
  vector<uint32_t>ids(target.size());iota(ids.begin(),ids.end(),0);Echelon e(f,source.size());e.eliminate(matrix,ids,"Young stabilization rank");rank_jobs++;return e.rows.size();
 }
 Query one(int a,int h,const vector<int>&w){if(explicit_cones)return explicit_many({a},h,w);auto lower=w;lower[a]-=shifts[a];auto t=basis(h,w),s=basis(h,lower),tp=basis(h-1,w),sp=basis(h-1,lower);auto r=rank(s,t,a),rp=rank(sp,tp,a);ranks.push_back({0,a,h,w,s.size(),t.size(),r});ranks.push_back({0,a,h-1,w,sp.size(),tp.size(),rp});uint64_t n=t.size()-r+sp.size()-rp;return {n,n,true,"exact_single_quotient_LES"};}
 Reduced initial_many(const vector<int>&directions,int cap,const vector<vector<int>>&scope){
  Reduced r(f);unordered_map<uint32_t,uint32_t>id;vector<uint32_t>targets;
  for(auto&w:scope)for(int h=0;h<=cap;h++)for(auto i:basis(h,w))if(!id.count(i)){id[i]=r.cells.size();targets.push_back(i);r.cells.push_back({h,w});r.columns.emplace_back();}
  for(auto target:targets){
   for(auto a0:directions)for(auto x:square(target,a0))if(id.count(x.col))r.add(id[target],id[x.col],Mask(1)<<a0,x.value);
   for(size_t k=0;k<directions.size();k++)for(size_t l=k+1;l<directions.size();l++){auto a= directions[k],b=directions[l];for(auto x:braid(target,a,b))if(id.count(x.col))r.add(id[target],id[x.col],(Mask(1)<<a)|(Mask(1)<<b),a<b?f.sub(0,x.value):uint32_t(x.value));}
  }
  r.verify(shifts);return r;
 }
 vector<vector<int>>window(const vector<int>&w,const vector<int>&active,int maximum_subset)const{
  vector<vector<int>>out;auto visit=[&](auto&&self,size_t at,int used,vector<int>value)->void{if(used>maximum_subset)return;if(at==active.size()){if(all_of(value.begin(),value.end(),[](int x){return x>=0;}))out.push_back(move(value));return;}self(self,at+1,used,value);value[active[at]]-=shifts[active[at]];self(self,at+1,used+1,move(value));};visit(visit,0,0,w);return out;
 }
 const Reduced&pair_model(int a,int b,int h,const vector<int>&w){
  auto key=make_tuple(a,b,h,w);auto it=pairs.find(key);if(it!=pairs.end())return it->second;if(pairs.size()>=8)pairs.erase(pairs.begin());
  Reduced cached(f);if(read_pair&&read_pair(a,b,h,w,cached)){cached.verify(shifts);return pairs.emplace(key,move(cached)).first->second;}
  auto started=Clock::now();auto raw=initial_many({a,b},h,window(w,{a,b},2));auto allowed=window(w,{b},1);peak_raw_cells=max<uint64_t>(peak_raw_cells,raw.cells.size());peak_coefficients=max(peak_coefficients,raw.entries());
  auto reduced=raw.quotient(a,shifts,W,h+1,&allowed);reduced.verify(shifts);reduced.reduce(shifts);
  if(write_pair)write_pair(a,b,h,w,raw,reduced);
  peak_reduced_cells=max<uint64_t>(peak_reduced_cells,reduced.cells.size());peak_coefficients=max(peak_coefficients,reduced.entries());total_cancellations+=reduced.cancellations.size();if(elapsed(started)>1)logline("YOUNG_REDUCED direction="+to_string(a+1)+" cells="+to_string(reduced.cells.size())+" coefficients="+to_string(reduced.entries())+" cancellations="+to_string(reduced.cancellations.size()),true);
  return pairs.emplace(key,move(reduced)).first->second;
 }
 Query on_model(const Reduced&r,Mask prior,int b,int h,const vector<int>&w){
  auto low=w;low[b]-=shifts[b];
  auto at=[&](int degree,const vector<int>&weight){vector<uint32_t>v;for(uint32_t i=0;i<r.cells.size();i++)if(r.cells[i].h==degree&&r.cells[i].weight==weight)v.push_back(i);return v;};
  auto matrix_rank=[&](const vector<uint32_t>&s,const vector<uint32_t>&t){if(s.empty()||t.empty())return uint64_t(0);vector<int32_t>local(r.cells.size(),-1);for(uint32_t j=0;j<t.size();j++)local[t[j]]=j;vector<vector<Entry>>m(t.size());for(uint32_t j=0;j<s.size();j++)for(auto&[row,p]:r.columns[s[j]])if(local[row]>=0){auto v=p.find(Mask(1)<<b);if(v!=p.end())m[local[row]].push_back({j,v->second});}vector<uint32_t>ids(t.size());iota(ids.begin(),ids.end(),0);Echelon e(f,s.size());e.eliminate(m,ids,"transferred Young stabilization rank");rank_jobs++;return uint64_t(e.rows.size());};
  auto t=at(h,w),s=at(h,low),tp=at(h-1,w),sp=at(h-1,low);auto rk=matrix_rank(s,t),rkp=matrix_rank(sp,tp);ranks.push_back({prior,b,h,w,s.size(),t.size(),rk});ranks.push_back({prior,b,h-1,w,sp.size(),tp.size(),rkp});auto n=t.size()-rk+sp.size()-rkp;return {n,n,true,"exact_sequential_reduced_LES"};
 }
 Query two(int a,int b,int h,const vector<int>&w){if(explicit_cones){auto allowed=vector<vector<int>>{w};auto cone=pair_model(a,b,h,w).quotient(b,shifts,W,h+1,&allowed);return cone_homology(cone,h,w,(Mask(1)<<a)|(Mask(1)<<b));}return on_model(pair_model(a,b,h,w),Mask(1)<<a,b,h,w);}
 Query low_many(Mask mask,int h,const vector<int>&w){
  auto key=make_pair(mask,w);auto it=low_models.find(key);vector<int>active;for(auto a:order)if(mask&(Mask(1)<<a))active.push_back(a);auto last=active.back();
  if(it==low_models.end()){
   if(low_models.size()>=8)low_models.erase(low_models.begin());
   // h_I raises base degree by |I|-1. For final degrees <=1,
   // coherences of arity >=3 cannot enter, including incoming boundaries.
   auto r=initial_many(active,1,window(w,active,2));peak_raw_cells=max<uint64_t>(peak_raw_cells,r.cells.size());peak_coefficients=max(peak_coefficients,r.entries());
   for(size_t i=0;i+1<active.size();i++){
    Reduced cached(f);if(read_low_stage&&read_low_stage(mask,i,w,cached)){r=move(cached);continue;}
    vector<int>remaining(active.begin()+i+1,active.end());auto allowed=window(w,remaining,2);auto next=r.quotient(active[i],shifts,W,2,&allowed);next.verify(shifts);next.reduce(shifts);next.truncate(1);next.verify(shifts);peak_reduced_cells=max<uint64_t>(peak_reduced_cells,next.cells.size());peak_coefficients=max(peak_coefficients,next.entries());total_cancellations+=next.cancellations.size();if(write_low_stage)write_low_stage(mask,i,w,r,next);r=move(next);
   }
   it=low_models.emplace(key,move(r)).first;
  }
  if(explicit_cones){auto allowed=vector<vector<int>>{w};auto cone=it->second.quotient(last,shifts,W,h+1,&allowed);return cone_homology(cone,h,w,mask);}
  return on_model(it->second,mask&~(Mask(1)<<last),last,h,w);
 }
 Query get(Mask directions,int h,const vector<int>&w){
  if(h<0||any_of(w.begin(),w.end(),[](int x){return x<0;}))return {};for(size_t a=0;a<blocks.size();a++)if(w[a]<blocks[a]-1)return {};
  auto key=make_tuple(directions,h,w);auto it=answers.find(key);if(it!=answers.end())return it->second;
  Query result;
  if(!directions){result.lower=result.upper=basis(h,w).size();result.reason="minimal_model";}
  else if(__builtin_popcountll(directions)==1)result=one(__builtin_ctzll(directions),h,w);
  else if(__builtin_popcountll(directions)==2){vector<int>a;for(auto i:order)if(directions&(Mask(1)<<i))a.push_back(i);result=two(a[0],a[1],h,w);}
  else if(h<=1)result=low_many(directions,h,w);
  else if(explicit_cones&&__builtin_popcountll(directions)==3&&[&](){for(size_t a=0;a<blocks.size();a++)if((directions&(Mask(1)<<a))&&w[a]-shifts[a]<blocks[a]-1)return true;return false;}()){
   vector<int>active;for(auto a:order)if(directions&(Mask(1)<<a))active.push_back(a);result=explicit_many(active,h,w);
  }
  else{
   result.upper=UINT64_MAX;result.exact=false;result.reason="higher_coherence_or_transferred_rank_missing";
   for(auto a:order)if(directions&(Mask(1)<<a)){auto rest=directions&~(Mask(1)<<a);auto low=w;low[a]-=shifts[a];auto t=get(rest,h,w),s=get(rest,h,low),tp=get(rest,h-1,w),sp=get(rest,h-1,low);
    auto x=t.lower>s.upper?t.lower-s.upper:0,y=sp.lower>tp.upper?sp.lower-tp.upper:0;if(UINT64_MAX-t.upper<sp.upper||UINT64_MAX-x<y)throw runtime_error("LES bound exceeds 64-bit storage");auto upper=t.upper+sp.upper;auto lower=x+y;result.upper=min(result.upper,upper);result.lower=max(result.lower,lower);
   }
   result.exact=result.lower==result.upper;if(!result.upper)result.reason="LES_vanishing_without_higher_cone";else if(result.exact)result.reason="LES_forced_dimension";
  }
  if(result.lower>result.upper)throw runtime_error("inconsistent LES bounds");answers.emplace(key,result);return result;
 }
};
}
