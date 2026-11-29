#include "../src/strip.hpp"

int main(){try{
 uint64_t state=648731;auto random=[&](){state^=state<<13;state^=state>>7;state^=state<<17;return state;};
 for(uint32_t prime:{3u,31u,2147483647u})for(size_t limit:{size_t(7),size_t(4096)}){
  Field f{prime};constexpr uint32_t columns=48,count=137;
  vector<vector<Entry>>matrix(count);vector<uint32_t>order(count);iota(order.begin(),order.end(),0);vector<uint8_t>used(count);
  for(auto&row:matrix)for(uint32_t col=0;col<columns;col++)if(random()%11==0)row.push_back({col,uint32_t(1+random()%(prime-1))});
  stable_sort(order.begin(),order.end(),[&](auto a,auto b){return matrix[a].size()<matrix[b].size();});
  InitialResidual residual(matrix,order,used,columns,f,limit);
  for(int attempt=0;attempt<80;attempt++){
   // Later queries include rows selected after the sparse index was built.
   if(attempt%3==0)used[random()%count]=1;
   vector<uint32_t>dense(columns);vector<Entry>sparse;
   for(uint32_t col=0;col<columns;col++)if(random()%(attempt%4==0?2:13)==0){dense[col]=1+random()%(prime-1);sparse.push_back({col,dense[col]});}
   vector<uint8_t>expected(count);size_t nonzero=0;
   for(uint32_t row=0;row<count;row++)if(!used[row]){uint32_t value=0;for(auto e:matrix[row])value=f.add(value,f.mul(e.value,dense[e.col]));expected[row]=value!=0;nonzero+=expected[row];}
   for(auto actual:{residual.dense(dense),residual.sparse(sparse)}){
    if(actual.size()!=min(nonzero,limit))throw runtime_error("wrong residual witness count");
    vector<uint8_t>seen(count);for(auto row:actual){if(!expected[row]||seen[row])throw runtime_error("invalid or repeated residual witness");seen[row]=1;}
   }
  }
 }
 for(uint32_t prime:{3u,31u,2147483647u}){
  Field f{prime};constexpr uint32_t columns=48,count=73;vector<vector<Entry>>matrix(count);
  uint32_t row_number=0;
  for(auto&row:matrix){vector<uint32_t>v(columns);for(uint32_t i=0;i<24;i++)v[i]=row_number<24?uint32_t(i==row_number):uint32_t(random()%prime);
   for(uint32_t i=0;i<24;i++)v[i+24]=f.add(v[i],v[(i+1)%24]);
   for(uint32_t i=0;i<columns;i++)if(v[i])row.push_back({i,v[i]});row_number++;}
  Echelon copied(f,columns),selected(f,columns);
  for(uint32_t start=0;start<count;start+=17){vector<uint32_t>ids;vector<vector<Entry>>part;
   for(uint32_t i=start;i<min(count,start+17);i++){uint32_t row=(i*29)%count;ids.push_back(row);part.push_back(matrix[row]);}
   copied.eliminate(part,ids,"test copied");selected.eliminate(matrix,ids,"test selected",true);}
  if(copied.independent!=selected.independent||copied.freecols()!=selected.freecols())throw runtime_error("selected-row elimination changed the pivot profile");
  if(selected.freecols().size()!=24)throw runtime_error("wrong rank for the known 24-dimensional kernel");
  copied.dependencies();selected.dependencies();
  selected.prepare_kernel_lifts();
  if(!selected.rows.empty()||!selected.lower.empty()||!selected.lower_inverse.empty())throw runtime_error("kernel lift retained elimination rows");
  for(int repeat=0;repeat<3;repeat++)for(auto j:selected.freecols()){
   auto a=copied.lift(j),b=selected.lift(j);if(a.size()!=b.size())throw runtime_error("cycle workspace changed the kernel");
   vector<uint32_t>v(columns);for(size_t i=0;i<a.size();i++){if(a[i].col!=b[i].col||a[i].value!=b[i].value)throw runtime_error("selected-row lift differs");v[b[i].col]=b[i].value;}
   if(v[j]!=1)throw runtime_error("kernel lift lost its free coordinate");
   for(auto&row:matrix){uint32_t sum=0;for(auto e:row)sum=f.add(sum,f.mul(e.value,v[e.col]));if(sum)throw runtime_error("kernel lift has nonzero residual");}
  }
 }
 // Verify Delayed31Row sparse-to-dense transition and dense load match exact F31 arithmetic.
 {
  constexpr uint32_t cols=2048;
  Field f{31};
  Delayed31Row<int32_t>w(cols);
  vector<uint32_t>ref(cols,0),id_order(cols);iota(id_order.begin(),id_order.end(),0);
  vector<Entry>init;
  for(uint32_t c=0;c<cols;c++)if(random()%5==0){uint32_t v=1+random()%30;init.push_back({c,v});ref[c]=v;}
  w.load(init,false,id_order);
  vector<vector<Entry>>pivots(cols);
  for(uint32_t c=0;c<cols/2;c++){
   pivots[c].push_back({c,1});
   for(uint32_t j=c+1;j<cols;j+=13)pivots[c].push_back({j,uint32_t(1+(c+j)%30)});
  }
  uint32_t col,val;
  while(w.next(col,val)){
   if(val!=ref[col])throw runtime_error("Delayed31Row mismatch on column "+to_string(col));
   ref[col]=0;
   if(!pivots[col].empty()){
    w.subtract(pivots[col],val);
    for(size_t k=1;k<pivots[col].size();k++)ref[pivots[col][k].col]=f.sub(ref[pivots[col][k].col],f.mul(val,pivots[col][k].value));
   }
  }
  for(uint32_t c=0;c<cols;c++)if(ref[c])throw runtime_error("Delayed31Row missed nonzero column "+to_string(c));
 }
 logline("PASS sparse/dense residuals, incremental selected rows, repeated kernel lifts, and delayed F31 sparse/dense transitions");
 }catch(const exception&e){cerr<<e.what()<<"\n";return 1;}}
