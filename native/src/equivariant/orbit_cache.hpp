#pragma once
namespace equivariant {
inline void save_orbit_work(const filesystem::path&path,const vector<OrbitModule>&modules,uint64_t config,uint64_t source,int n,int sector,uint32_t prime){
 BinaryWriter w(path);write_header(w,"orbit_work_v1",config,source,n,sector,prime);w.var(modules.size());
 for(auto&m:modules){check_resources();w.var(m.p);w.var(m.w);w.var(m.representative);w.var(m.dimension);w.var(m.sectors.size());for(size_t j=0;j<m.sectors.size();j++){w.var(m.sectors[j]);w.var(m.section[j]);}
  w.var(m.stabilizer.size());for(size_t h=0;h<m.stabilizer.size();h++){w.var(m.stabilizer[h]);for(auto&column:m.matrices[h]){w.var(column.size());for(auto x:column){w.var(x.col);w.var(x.value);}}}
  if(m.lifts.size()!=m.dimension)throw runtime_error("orbit lift count mismatch");w.var(m.lifts.size());size_t count=0;for(auto&g:m.lifts){if((count++&127)==0)check_resources();write_gen(w,g);}
 }w.finish();
}
inline vector<OrbitModule>load_orbit_work(const filesystem::path&path,uint64_t config,uint64_t source,int n,int sector,uint32_t prime,const Automorphisms&a,size_t source_count){
 BinaryReader r(path);bool packed=read_header(r,"orbit_work_v1",config,source,n,sector,prime);auto count=r.var();if(count>64)throw runtime_error("invalid orbit degree count");vector<OrbitModule>out(count);
 for(auto&m:out){check_resources();m.p=r.var();m.w=r.var();m.representative=r.var();m.dimension=r.var();if(m.w!=n||m.representative!=sector||m.p<1||m.p>n)throw runtime_error("invalid orbit degree");auto sectors=r.var();if(sectors>a.products)throw runtime_error("invalid orbit sectors");m.sectors.resize(sectors);m.section.resize(sectors);m.ids.resize(sectors);for(size_t j=0;j<sectors;j++){m.sectors[j]=r.var();m.section[j]=r.var();if(unsigned(m.sectors[j])>=a.products||m.section[j]>=a.size||(j&&m.sectors[j]<=m.sectors[j-1]))throw runtime_error("invalid orbit transporter");}
  auto stabilizers=r.var();if(!stabilizers||stabilizers>a.size)throw runtime_error("invalid orbit stabilizer");check_resources(stabilizers*uint64_t(m.dimension)*sizeof(vector<Entry>));m.stabilizer.resize(stabilizers);m.stabilizer_index.assign(a.size,-1);m.matrices.resize(stabilizers,vector<vector<Entry>>(m.dimension));
  for(size_t h=0;h<stabilizers;h++){auto k=r.var();if(k>=a.size||m.stabilizer_index[k]>=0)throw runtime_error("invalid orbit action");m.stabilizer[h]=k;m.stabilizer_index[k]=h;for(auto&column:m.matrices[h]){auto length=r.var();if(length>m.dimension)throw runtime_error("invalid action column");check_resources(length*sizeof(Entry));column.reserve(length);for(size_t j=0;j<length;j++){auto col=r.var(),value=r.var();if(col>=m.dimension||!value||value>=prime)throw runtime_error("invalid action coefficient");column.push_back({uint32_t(col),uint32_t(value)});}}}
  if(r.var()!=m.dimension)throw runtime_error("invalid lift count");m.lifts.reserve(m.dimension);for(uint32_t i=0;i<m.dimension;i++){auto g=read_gen(r,packed);if(g.p!=m.p||g.w!=n||g.s!=sector)throw runtime_error("invalid cached lift");for(auto&t:g.d)if(t.target>=source_count)throw runtime_error("invalid cached target");m.lifts.push_back(move(g));}
 }r.finish();return out;
}
}
