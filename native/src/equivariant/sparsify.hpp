#pragma once
namespace equivariant {
// Change basis INSIDE the invariant span of the averaged cycle lifts. This
// preserves strict equivariance without averaging a second time. Augmenting
// the rows by an identity matrix records the invertible basis change S;
// all stabilizer matrices are replaced by S^-1 rho(h) S.
inline bool sparsify_cycle_basis(OrbitModule&module,const EquivariantState&state,Field f){
 if(module.dimension<2||module.dimension>1024)return false;
 uint64_t before=0,actions_before=0;for(auto&g:module.lifts)before+=g.d.size();for(auto&matrix:module.matrices)for(auto&column:matrix)actions_before+=column.size();
 if(before>3000000)return false;Basis basis(state.chain.gs,module.p-1,module.w,module.representative);
 if(uint64_t(basis.size)+module.dimension>INT32_MAX)return false;
#ifdef HUR_PACKED31
 if(uint64_t(basis.size)+module.dimension>=(1u<<27))return false;
#endif
 uint64_t extra=uint64_t(basis.size)*64+before*24;auto resident=resident_bytes();if(resident>=memory_limit||extra>(memory_limit-resident)/2)return false;
 vector<vector<Entry>>matrix(module.dimension);vector<uint32_t>ids(module.dimension);iota(ids.begin(),ids.end(),0);
 for(uint32_t i=0;i<module.dimension;i++){
  for(auto&t:module.lifts[i].d){auto offset=basis.offset[t.target];if(offset<0)throw runtime_error("sparse cycle basis left its chain module");matrix[i].push_back({uint32_t(offset)+word_index[module.w-state.chain.gs[t.target].w][t.word],uint32_t(t.residue)});}
  sort(matrix[i].begin(),matrix[i].end(),[](auto a,auto b){return a.col<b.col;});matrix[i].push_back({basis.size+i,1});
 }
 Echelon reduced(f,basis.size+module.dimension,false);reduced.eliminate(matrix,ids,"equivariant cycle basis");
 if(reduced.rows.size()!=module.dimension)throw runtime_error("equivariant cycle lifts became dependent");
 vector<Gen>lifts;vector<vector<Entry>>change;uint64_t after=0;
 for(auto&row:reduced.rows){Gen g{module.p,module.w,module.representative,{}};vector<Entry>coordinates;
  for(auto x:row)if(x.col<basis.size){auto [target,word]=basis.decode(x.col);g.d.push_back({target,word,x.value});}else coordinates.push_back({x.col-basis.size,x.value});
  if(g.d.empty())throw runtime_error("cycle basis pivot entered the augmentation");normalize(g,f);after+=g.d.size();lifts.push_back(move(g));change.push_back(move(coordinates));
 }
 if(after>=before)return false;Span conversion(module.dimension,f);for(auto&column:change)if(!conversion.add(column))throw runtime_error("singular cycle basis change");
 vector<vector<vector<Entry>>>actions;uint64_t actions_after=0;actions.reserve(module.matrices.size());
 for(auto&old:module.matrices){check_resources();vector<vector<Entry>>next;next.reserve(module.dimension);
  for(auto&column:change){auto value=conversion.reduce(apply_matrix(old,column,f));if(!value.remainder.empty())throw runtime_error("cycle basis action left the module");actions_after+=value.coordinates.size();next.push_back(move(value.coordinates));}
  // Bound extra representation storage as well as differential storage.
  if(actions_after+after>actions_before+before)return false;actions.push_back(move(next));
 }
 logline("SPARSE_LIFTS w="+to_string(module.w)+" sector="+to_string(module.representative)+" p="+to_string(module.p)+" terms="+to_string(before)+"->"+to_string(after)+" action_terms="+to_string(actions_before)+"->"+to_string(actions_after));
 module.lifts=move(lifts);module.matrices=move(actions);return true;
}
}
