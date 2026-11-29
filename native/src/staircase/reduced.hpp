#pragma once
// A differential over an exterior coefficient algebra. Exterior coefficients
// encode uninstantiated quotient directions, not copies of the chain complex.
// Constant cancellations transfer every retained coefficient at once.
namespace staircase {
using Mask=uint64_t;
inline int parity(Mask x){return __builtin_popcountll(x)&1;}
inline int wedge_sign(Mask a,Mask b){int s=0;while(a){auto bit=__builtin_ctzll(a);a&=a-1;s^=parity(b&((Mask(1)<<bit)-1));}return s?-1:1;}
using Poly=map<Mask,uint32_t>;
struct Cell {int h;vector<int>weight;};
struct Cancellation {uint32_t source,target,inverse;};
struct Reduced {
 Field field;vector<Cell>cells;vector<map<uint32_t,Poly>>columns;
 vector<Cancellation>cancellations;
 explicit Reduced(Field f):field(f){}
 void add(uint32_t row,uint32_t col,Mask mask,uint32_t value){if(!value)return;static thread_local uint64_t operations=0;if((++operations&4095)==0)check_resources();auto&v=columns.at(col)[row][mask];v=field.add(v,value);if(!v){columns[col][row].erase(mask);if(columns[col][row].empty())columns[col].erase(row);}}
 static int sum(const vector<int>&v){return accumulate(v.begin(),v.end(),0);}
 void verify(const vector<int>&shifts, bool square=true)const{
  for(uint32_t c=0;c<cells.size();c++)for(auto&[r,p]:columns[c])for(auto [mask,v]:p){
   if(!v||r>=cells.size())throw runtime_error("invalid reduced coefficient");
   if(cells[r].h!=cells[c].h+__builtin_popcountll(mask)-1)throw runtime_error("reduced differential has wrong homological degree");
   auto w=cells[c].weight;for(size_t a=0;a<shifts.size();a++)if(mask&(Mask(1)<<a))w[a]+=shifts[a];if(w!=cells[r].weight)throw runtime_error("reduced differential has wrong multigrading");
  }
  if(!square)return;
  for(uint32_t c=0;c<cells.size();c++){
   map<pair<uint32_t,Mask>,uint32_t>out;
   for(auto&[mid,a]:columns[c])for(auto [ma,va]:a)for(auto&[r,b]:columns[mid])for(auto [mb,vb]:b)if(!(ma&mb)){
    auto z=field.mul(va,vb);if(parity(ma)^(wedge_sign(ma,mb)<0))z=field.sub(0,z);auto&v=out[{r,ma|mb}];v=field.add(v,z);
   }
   for(auto [key,v]:out)if(v)throw runtime_error("reduced coherence identity D^2=0 failed");
   if((c&127)==0)check_resources();
  }
 }
 // Instantiate just one exterior direction. The other directions remain
 // polynomial coefficients. This creates two copies once, then cancels.
 Reduced quotient(int a,const vector<int>&shifts,int maximum_weight,int maximum_h,const vector<vector<int>>*allowed=nullptr)const{
  Reduced out(field);vector<array<int32_t,2>>ids(cells.size(),array<int32_t,2>{-1,-1});
  for(uint32_t i=0;i<cells.size();i++)for(int e=0;e<2;e++){
   auto c=cells[i];c.h+=e;c.weight[a]+=e*shifts[a];if(c.h>maximum_h||sum(c.weight)>maximum_weight||(allowed&&find(allowed->begin(),allowed->end(),c.weight)==allowed->end()))continue;ids[i][e]=out.cells.size();out.cells.push_back(move(c));out.columns.emplace_back();
  }
  Mask bit=Mask(1)<<a;
  for(uint32_t c=0;c<cells.size();c++)for(int e=0;e<2;e++)if(ids[c][e]>=0)for(auto&[r,p]:columns[c])for(auto [mask,v]:p){
   int used=bool(mask&bit);if(used>e)continue;Mask rest=mask&~bit;int er=e-used;auto row=ids[r][er];if(row<0)continue;
   // E_a tensor_R -: differential contributes (-1)^e. Reorder a
   // before the remaining variables, then move those past E_a.
   int sign=e^(used?parity(rest&(bit-1)):0)^(parity(rest)&er);
   out.add(row,ids[c][e],rest,sign?field.sub(0,v):v);
  }
  return out;
 }
 void reduce(const vector<int>&shifts){
  vector<uint8_t>alive(cells.size(),1);size_t done=0;
  vector<set<uint32_t>>incoming_rows(cells.size());deque<uint32_t>ready;vector<uint8_t>queued(cells.size());
  auto schedule=[&](uint32_t c){if(!queued[c]&&alive[c]){queued[c]=1;ready.push_back(c);}};
  for(uint32_t c=0;c<cells.size();c++)for(auto&[r,p]:columns[c]){incoming_rows[r].insert(c);if(p.count(0))schedule(c);}
  while(!ready.empty()){uint32_t b=ready.front(),a=0,value=0;ready.pop_front();queued[b]=0;if(!alive[b])continue;
   for(auto&[r,p]:columns[b])if(alive[r]){auto it=p.find(0);if(it!=p.end()){a=r;value=it->second;break;}}
   if(!value)continue;if(a==b)throw runtime_error("constant differential loop");auto inverse=field.inv(value);
   auto outgoing=columns[b];vector<pair<uint32_t,Poly>>incoming;
   const bool audit=getenv("HUR_VERIFY_CANCELLATIONS")!=nullptr;vector<map<uint32_t,Poly>>old;if(audit)old=columns;
   for(auto c:incoming_rows[a])if(alive[c]&&c!=a&&c!=b)incoming.push_back({c,columns[c].at(a)});
   for(auto&[c,pa]:incoming)for(auto&[r,pb]:outgoing)if(r!=a&&r!=b&&alive[r])for(auto [ma,va]:pa)for(auto [mb,vb]:pb)if(!(ma&mb)){
    auto z=field.mul(field.mul(va,vb),inverse);if(wedge_sign(ma,mb)>0)z=field.sub(0,z);add(r,c,ma|mb,z);if(columns[c].count(r))incoming_rows[r].insert(c);else incoming_rows[r].erase(c);if(!(ma|mb))schedule(c);
   }
   for(auto c:incoming_rows[a])columns[c].erase(a);for(auto c:incoming_rows[b])columns[c].erase(b);incoming_rows[a].clear();incoming_rows[b].clear();for(auto&[r,p]:columns[a])incoming_rows[r].erase(a);for(auto&[r,p]:columns[b])incoming_rows[r].erase(b);columns[a].clear();columns[b].clear();
   if(audit){
    using V=map<uint32_t,Poly>;
    auto put=[&](V&v,uint32_t i,Mask m,uint32_t c){if(!c)return;auto&x=v[i][m];x=field.add(x,c);if(!x){v[i].erase(m);if(v[i].empty())v.erase(i);}};
    auto plus=[&](V a0,const V&b0,bool minus=false){for(auto&[i,p]:b0)for(auto [m,c]:p)put(a0,i,m,minus?field.sub(0,c):c);return a0;};
    auto apply=[&](const vector<V>&matrix,const V&v,int degree){V out;for(auto&[i,p]:v)for(auto [m,c]:p)for(auto&[r,q]:matrix[i])for(auto [n,d]:q)if(!(m&n)){auto z=field.mul(c,d);if((degree&1)&&parity(m))z=field.sub(0,z);if(wedge_sign(m,n)<0)z=field.sub(0,z);put(out,r,m|n,z);}return out;};
    vector<V>hom(cells.size());hom[a][b][0]=inverse;
    auto projection=[&](const V&v){auto out=plus(v,apply(old,apply(hom,v,1),-1),true);out.erase(a);out.erase(b);return out;};
    auto inclusion=[&](const V&v){return plus(v,apply(hom,apply(old,v,-1),1),true);};
    for(uint32_t k=0;k<cells.size();k++)if(alive[k]){
     V v;v[k][0]=1;auto pv=projection(v);
     if(plus(v,inclusion(pv),true)!=plus(apply(old,apply(hom,v,1),-1),apply(hom,apply(old,v,-1),1)))throw runtime_error("contraction identity 1-IP=dH+Hd failed");
     if(projection(apply(old,v,-1))!=apply(columns,pv,-1))throw runtime_error("projection chain-map identity failed");
     if(k!=a&&k!=b){if(projection(inclusion(v))!=v)throw runtime_error("contraction identity PI=1 failed");if(apply(old,inclusion(v),-1)!=inclusion(apply(columns,v,-1)))throw runtime_error("inclusion chain-map identity failed");}
    }
   }
   alive[a]=alive[b]=0;cancellations.push_back({b,a,inverse});
   if((++done&63)==0){check_resources();progress_count(done);}
  }
  vector<int32_t>map(cells.size(),-1);Reduced out(field);out.cancellations=cancellations;
  for(uint32_t i=0;i<cells.size();i++)if(alive[i]){map[i]=out.cells.size();out.cells.push_back(cells[i]);out.columns.emplace_back();}
  for(uint32_t c=0;c<cells.size();c++)if(alive[c])for(auto&[r,p]:columns[c])if(alive[r])out.columns[map[c]][map[r]]=p;
  cells=move(out.cells);columns=move(out.columns);verify(shifts);
 }
 uint64_t entries()const{uint64_t n=0;for(auto&c:columns)for(auto&[r,p]:c)n+=p.size();return n;}
 void truncate(int maximum_h){
  vector<int32_t>ids(cells.size(),-1);Reduced out(field);out.cancellations=cancellations;
  for(uint32_t i=0;i<cells.size();i++)if(cells[i].h<=maximum_h){ids[i]=out.cells.size();out.cells.push_back(cells[i]);out.columns.emplace_back();}
  for(uint32_t c=0;c<cells.size();c++)if(ids[c]>=0)for(auto&[r,p]:columns[c])if(ids[r]>=0)out.columns[ids[c]][ids[r]]=p;
  cells=move(out.cells);columns=move(out.columns);
 }
};
}
