#pragma once
namespace equivariant {
vector<uint32_t>subgroup_generators(const Automorphisms&,const vector<uint32_t>&);
using Operator=vector<Entry>;
inline Operator op_add(const Operator&a,const Operator&b,Field f,uint32_t scale=1){
 map<uint32_t,uint32_t>sum;for(auto x:a)sum[x.col]=f.add(sum[x.col],x.value);for(auto x:b)sum[x.col]=f.add(sum[x.col],f.mul(scale,x.value));Operator out;for(auto [k,v]:sum)if(v)out.push_back({k,v});return out;
}
inline Operator op_scale(Operator a,uint32_t scale,Field f){for(auto&x:a)x.value=f.mul(x.value,scale);return a;}
inline Operator op_mul(const Operator&a,const Operator&b,const Automorphisms&group,Field f){
 map<uint32_t,uint32_t>sum;for(auto x:a)for(auto y:b){auto k=group.mul(x.col,y.col);sum[k]=f.add(sum[k],f.mul(x.value,y.value));}Operator out;for(auto [k,v]:sum)if(v)out.push_back({k,v});return out;
}
inline uint32_t power(uint32_t a,uint64_t n,Field f){uint32_t out=1;for(;n;n>>=1,a=f.mul(a,a))if(n&1)out=f.mul(out,a);return out;}
inline uint32_t order(const Automorphisms&a,uint32_t g){auto k=g;uint32_t n=1;while(k){k=a.mul(g,k);if(++n>a.size)throw runtime_error("invalid symmetry element order");}return n;}
inline vector<Operator>cyclic_projectors(const Automorphisms&a,uint32_t generator,uint32_t n,Field f){
 Operator identity{{0,1}};if(n==1)return {identity};vector<uint32_t>powers(n);for(uint32_t j=1;j<n;j++)powers[j]=a.mul(generator,powers[j-1]);
 auto average=[&](){Operator out;auto scale=f.inv(n%f.p);for(auto g:powers)out.push_back({g,scale});return out;};
 if((f.p-1)%n==0){
  uint32_t root=0;for(uint32_t candidate=2;candidate<min<uint32_t>(f.p,10000);candidate++){auto r=power(candidate,(f.p-1)/n,f);bool primitive=true;for(uint32_t d=1;d<n;d++)if(n%d==0&&power(r,d,f)==1){primitive=false;break;}if(primitive){root=r;break;}}
  if(!root)throw runtime_error("could not find a required small root of unity");vector<Operator>out;
  for(uint32_t chi=0;chi<n;chi++){Operator e;auto value=1u,step=power(f.inv(root),chi,f),scale=f.inv(n%f.p);for(auto g:powers){e.push_back({g,f.mul(value,scale)});value=f.mul(value,step);}out.push_back(move(e));}return out;
 }
 if(n==4&&f.p%4==3){
  Operator plus,minus;auto quarter=f.inv(4);for(uint32_t j=0;j<4;j++){plus.push_back({powers[j],quarter});minus.push_back({powers[j],j%2?f.sub(0,quarter):quarter});}
  return {plus,minus,op_scale(op_add(identity,{{powers[2],1}},f,f.p-1),f.inv(2),f)};
 }
 if(n==3&&(f.p%3)==2){auto trivial=average();return {trivial,op_add(identity,trivial,f,f.p-1)};}
 if(n==5){uint32_t q=f.p%5;if(q==2||q==3){auto trivial=average();return {trivial,op_add(identity,trivial,f,f.p-1)};}}
 if(n==6&&f.p%3==2){
  auto p2=cyclic_projectors(a,powers[3],2,f),p3=cyclic_projectors(a,powers[2],3,f);vector<Operator>out;for(auto&e:p2)for(auto&v:p3)out.push_back(op_mul(e,v,a,f));return out;
 }
 return {};
}
inline vector<Operator>s3_projectors(const Automorphisms&a,uint32_t r,uint32_t t,Field f){
 Operator trivial,sign;auto scale=f.inv(6%f.p);uint32_t rp=0;for(int i=0;i<3;i++){trivial.push_back({rp,scale});sign.push_back({rp,scale});auto g=a.mul(rp,t);trivial.push_back({g,scale});sign.push_back({g,f.sub(0,scale)});rp=a.mul(r,rp);}
 auto standard=op_add(op_add({{0,1}},trivial,f,f.p-1),sign,f,f.p-1);
 return {trivial,sign,op_mul(standard,{{0,f.inv(2)},{t,f.inv(2)}},a,f)};
}
inline vector<Operator>primitive_operators(const Automorphisms&a,const OrbitModule&module,Field f){
 auto&C=module.stabilizer;auto n=C.size();
 for(auto g:C)if(order(a,g)==n)return cyclic_projectors(a,g,n,f);
 if(n==6){for(auto r:C)if(order(a,r)==3)for(auto t:C)if(order(a,t)==2&&a.mul(a.mul(t,r),t)==a.inverse[r])return s3_projectors(a,r,t,f);}
 if(n==12){
  for(auto z:C)if(order(a,z)==2){bool central=true;for(auto g:C)central&=a.mul(z,g)==a.mul(g,z);if(!central)continue;
   for(auto r:C)if(order(a,r)==3)for(auto t:C)if(t!=z&&order(a,t)==2&&a.mul(a.mul(t,r),t)==a.inverse[r]){
    set<uint32_t>subgroup;auto rp=0u;for(int j=0;j<3;j++){subgroup.insert(rp);subgroup.insert(a.mul(rp,t));rp=a.mul(r,rp);}if(subgroup.size()!=6||subgroup.count(z))continue;
    vector<Operator>out;for(auto&sign:cyclic_projectors(a,z,2,f))for(auto&e:s3_projectors(a,r,t,f))out.push_back(op_mul(sign,e,a,f));return out;
   }
  }
 }
 if(n==8){
  for(auto r:C)if(order(a,r)==4)for(auto t:C)if(order(a,t)==2&&t!=a.mul(r,r)&&a.mul(a.mul(t,r),t)==a.inverse[r]){
   auto center=a.mul(r,r);auto plus=Operator{{0,f.inv(2)},{center,f.inv(2)}};auto minus=Operator{{0,f.inv(2)},{center,f.sub(0,f.inv(2))}};vector<Operator>out;
   for(auto sign_r:{1u,f.p-1})for(auto sign_t:{1u,f.p-1})out.push_back(op_mul(op_mul(plus,{{0,f.inv(2)},{r,f.mul(sign_r,f.inv(2))}},a,f),{{0,f.inv(2)},{t,f.mul(sign_t,f.inv(2))}},a,f));
   out.push_back(op_mul(minus,{{0,f.inv(2)},{t,f.inv(2)}},a,f));return out;
  }
 }
 if(group_family==GroupFamily::dihedral&&group->degree==5&&n==20&&(f.p-1)%5==0){
  for(auto r:C)if(order(a,r)==5)for(auto t:C)if(order(a,t)==4){
   auto conjugate=a.mul(a.mul(t,r),a.inverse[t]);if(conjugate!=a.mul(r,r)&&conjugate!=a.mul(a.mul(r,r),r))continue;
   auto rotation=cyclic_projectors(a,r,5,f),quotient=cyclic_projectors(a,t,4,f);if(quotient.empty())continue;vector<Operator>out;for(auto&e:quotient)out.push_back(op_mul(rotation[0],e,a,f));out.push_back(rotation[1]);return out;
  }
 }
 // For a full symmetric factor use one Young primitive idempotent for each
 // partition. The projected seed generates an irreducible copy; closure is
 // independently checked on the actual lifted cycles before acceptance.
 if(group_family==GroupFamily::symmetric&&n==a.size){
  int selected=-1;for(size_t b=0;b<group->blocks.size();b++)if(group->blocks[b]>=4&&factorial_big(group->blocks[b])==n)selected=b;
  if(selected>=0){
   int d=group->degree,start=group->starts[selected],length=group->blocks[selected];
   map<vector<uint32_t>,uint32_t>indices;for(uint32_t k=0;k<a.size;k++)indices[a.letter[k]]=k;
   vector<pair<int,int>>pairs;vector<int>which(d*d,-1);for(int j=0;j<alphabet;j++){int first=-1,last=-1;auto g=letters[j];for(int i=0;i<d;i++)if(group->perms[size_t(g)*d+i]!=i){if(first<0)first=i;last=i;}pairs.push_back({first,last});which[first*d+last]=which[last*d+first]=j;}
   auto subgroup_operator=[&](const vector<vector<int>>&sets,bool signed_sum){
    Operator out;vector<int>permutation(d);iota(permutation.begin(),permutation.end(),0);
    function<void(size_t)>rec=[&](size_t at){if(at==sets.size()){vector<uint32_t>v;for(auto [u,w]:pairs)v.push_back(which[permutation[u]*d+permutation[w]]);auto found=indices.find(v);if(found==indices.end())throw runtime_error("Young operator left symmetry group");int parity=0;for(int i=0;i<d;i++)for(int j=i+1;j<d;j++)parity^=permutation[i]>permutation[j];out.push_back({found->second,signed_sum&&parity?f.p-1:1});return;}auto values=sets[at];sort(values.begin(),values.end());do{for(size_t j=0;j<values.size();j++)permutation[sets[at][j]]=values[j];rec(at+1);}while(next_permutation(values.begin(),values.end()));};rec(0);return out;
   };
   vector<Operator>out;vector<int>parts;integer_partitions(length,length,parts,[&](const vector<int>&partition){
    vector<vector<int>>rows,columns(partition[0]);int next=start;uint32_t hook=1;
    for(size_t i=0;i<partition.size();i++){vector<int>row;for(int j=0;j<partition[i];j++){row.push_back(next);columns[j].push_back(next++);int below=0;for(size_t ii=i+1;ii<partition.size();ii++)below+=partition[ii]>j;hook=f.mul(hook,partition[i]-j+below);}rows.push_back(move(row));}
    auto e=op_mul(subgroup_operator(rows,false),subgroup_operator(columns,true),a,f);out.push_back(op_scale(move(e),f.inv(hook),f));
   });return out;
  }
 }
 return {};
}

struct Span {
 Field f;uint32_t columns;vector<int32_t>pivot;vector<vector<Entry>>rows,coefficients;
 Span(uint32_t n,Field field):f(field),columns(n),pivot(n,-1){}
 struct Reduction {vector<Entry>remainder,coordinates;};
 Reduction reduce(const vector<Entry>&v)const{
  vector<uint32_t>sum(columns),coordinate(rows.size());for(auto x:v)sum[x.col]=f.add(sum[x.col],x.value);Reduction out;
  for(uint32_t j=0;j<columns;j++)if(sum[j]){auto value=sum[j];if(pivot[j]<0){out.remainder.push_back({j,value});continue;}auto index=pivot[j];for(size_t i=1;i<rows[index].size();i++){auto x=rows[index][i];sum[x.col]=f.sub(sum[x.col],f.mul(value,x.value));}for(auto x:coefficients[index])coordinate[x.col]=f.add(coordinate[x.col],f.mul(value,x.value));}
  for(uint32_t j=0;j<coordinate.size();j++)if(coordinate[j])out.coordinates.push_back({j,coordinate[j]});return out;
 }
 bool add(const vector<Entry>&v){
  auto reduced=reduce(v);if(reduced.remainder.empty())return false;uint32_t inverse=f.inv(reduced.remainder[0].value),p=reduced.remainder[0].col;vector<Entry>coefficient;
  for(auto x:reduced.coordinates)coefficient.push_back({x.col,f.sub(0,f.mul(inverse,x.value))});coefficient.push_back({uint32_t(rows.size()),inverse});for(auto&x:reduced.remainder)x.value=f.mul(x.value,inverse);pivot[p]=rows.size();rows.push_back(move(reduced.remainder));coefficients.push_back(move(coefficient));return true;
 }
};
inline vector<Entry>apply_matrix(const vector<vector<Entry>>&matrix,const vector<Entry>&v,Field f){vector<uint32_t>out(matrix.size());for(auto x:v)for(auto y:matrix[x.col])out[y.col]=f.add(out[y.col],f.mul(x.value,y.value));vector<Entry>result;for(uint32_t j=0;j<out.size();j++)if(out[j])result.push_back({j,out[j]});return result;}
inline bool entries_equal(const vector<Entry>&a,const vector<Entry>&b){if(a.size()!=b.size())return false;for(size_t i=0;i<a.size();i++)if(a[i].col!=b[i].col||a[i].value!=b[i].value)return false;return true;}

inline bool projected_basis(OrbitModule&module,const vector<Gen>&raw,const EquivariantState&state,const Automorphisms&a,Field f){
 auto operators=primitive_operators(a,module,f);if(operators.empty())return false;
 auto generators=subgroup_generators(a,module.stabilizer);Span total(module.dimension,f);vector<Gen>lifts;
 vector<vector<vector<Entry>>>matrices(module.stabilizer.size(),vector<vector<Entry>>(module.dimension));
 for(auto&op:operators)for(uint32_t seed=0;seed<module.dimension&&lifts.size()<module.dimension;seed++){
  vector<uint32_t>sum(module.dimension);for(auto term:op){auto hi=module.stabilizer_index[term.col];if(hi<0)throw runtime_error("primitive operator left stabilizer");for(auto x:module.matrices[hi][seed])sum[x.col]=f.add(sum[x.col],f.mul(term.value,x.value));}
  vector<Entry>coordinate;for(uint32_t j=0;j<sum.size();j++)if(sum[j])coordinate.push_back({j,sum[j]});if(total.reduce(coordinate).remainder.empty())continue;
  Gen projected{raw[seed].p,raw[seed].w,raw[seed].s,{}};for(auto term:op){auto image=transform(raw[seed],term.col,state,a,f);for(auto t:image.d){t.residue=f.mul(t.residue,term.value);projected.d.push_back(t);}}normalize(projected,f);
  Span block(module.dimension,f);block.add(coordinate);vector<vector<Entry>>classes{coordinate};vector<Gen>cycles{move(projected)};
  for(size_t j=0;j<classes.size();j++)for(auto g:generators){auto next=apply_matrix(module.matrices[module.stabilizer_index[g]],classes[j],f);auto reduced=block.reduce(next);auto image=transform(cycles[j],g,state,a,f);
   if(!reduced.remainder.empty()){block.add(next);classes.push_back(move(next));cycles.push_back(move(image));}
   else if(!same(image,combination(cycles,reduced.coordinates,f)))return false;
  }
  vector<vector<vector<Entry>>>generator_matrices;for(auto g:generators){vector<vector<Entry>>matrix;for(auto&v:classes){auto reduced=block.reduce(apply_matrix(module.matrices[module.stabilizer_index[g]],v,f));if(!reduced.remainder.empty())throw runtime_error("projected block is not invariant");matrix.push_back(move(reduced.coordinates));}generator_matrices.push_back(move(matrix));}
  vector<vector<vector<Entry>>>actions(a.size);vector<uint8_t>seen(a.size);seen[0]=1;actions[0].resize(classes.size());for(uint32_t i=0;i<classes.size();i++)actions[0][i]={{i,1}};vector<uint32_t>queue{0};
  for(size_t qi=0;qi<queue.size();qi++)for(size_t gi=0;gi<generators.size();gi++){
   auto next=a.mul(generators[gi],queue[qi]);vector<vector<Entry>>matrix;for(auto&column:actions[queue[qi]])matrix.push_back(apply_matrix(generator_matrices[gi],column,f));
   if(!seen[next]){seen[next]=1;actions[next]=move(matrix);queue.push_back(next);}else for(size_t i=0;i<matrix.size();i++)if(!entries_equal(matrix[i],actions[next][i]))throw runtime_error("projected representation failed a group relation");
  }
  uint32_t offset=lifts.size();for(auto&v:classes)if(!total.add(v))return false;
  for(size_t hi=0;hi<module.stabilizer.size();hi++)for(uint32_t i=0;i<classes.size();i++){auto column=actions[module.stabilizer[hi]][i];for(auto&x:column)x.col+=offset;matrices[hi][offset+i]=move(column);}
  for(auto&g:cycles)lifts.push_back(move(g));
 }
 if(lifts.size()!=module.dimension)return false;module.lifts=move(lifts);module.matrices=move(matrices);return true;
}
} // namespace equivariant
