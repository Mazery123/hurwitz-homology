#pragma once
// Exact sparse Gaussian elimination, choosing a short row and a low-degree
// column to limit fill. The final column permutation makes the factors triangular.
inline shared_ptr<Echelon>minfill_initial_space(vector<vector<Entry>>matrix,const vector<uint32_t>&ids,uint32_t ncols,Field f){
 auto e=make_shared<Echelon>(f,ncols);size_t nr=matrix.size();vector<vector<uint32_t>>incident(ncols);vector<uint32_t>degree(ncols),version(nr),seen(nr);vector<uint8_t>active(nr),pivoted(ncols);uint64_t live_entries=0,incidences=0;
 using Item=tuple<uint32_t,uint32_t,uint32_t>;priority_queue<Item,vector<Item>,greater<Item>>heap;
 for(uint32_t r=0;r<nr;r++)if(!matrix[r].empty()){active[r]=1;heap.push({matrix[r].size(),r,0});live_entries+=matrix[r].size();for(auto x:matrix[r]){incident[x.col].push_back(r);degree[x.col]++;incidences++;}}
 vector<vector<Entry>>factors;vector<uint32_t>pivots,independent;uint64_t factor_entries=0;uint32_t epoch=0;size_t pool=32;if(auto value=getenv("HUR_MINFILL_POOL"))pool=max<size_t>(1,strtoull(value,nullptr,10));auto started=Clock::now();progress_phase("minimum-fill sparse pivots",min<uint64_t>(nr,ncols));
 while(!heap.empty()){
  if((pivots.size()&127)==0){check_resources();progress_count(pivots.size(),pivots.size(),factor_entries+live_entries);}vector<Item>candidates;uint64_t score=UINT64_MAX;uint32_t chosen=UINT32_MAX,column=0;
  while(candidates.size()<pool&&!heap.empty()){auto item=heap.top();heap.pop();auto [length,r,v]=item;if(!active[r]||v!=version[r]||length!=matrix[r].size())continue;candidates.push_back(item);uint32_t c=matrix[r][0].col;for(auto x:matrix[r])if(degree[x.col]<degree[c]||(degree[x.col]==degree[c]&&x.col<c))c=x.col;auto cost=uint64_t(length-1)*(degree[c]-1);if(cost<score||(cost==score&&r<chosen)){score=cost;chosen=r;column=c;}if(!score)break;}
  if(chosen==UINT32_MAX)break;for(auto item:candidates)if(get<1>(item)!=chosen)heap.push(item);
  auto pivot=move(matrix[chosen]);auto at=lower_bound(pivot.begin(),pivot.end(),column,[](auto x,uint32_t c){return x.col<c;});if(at==pivot.end()||at->col!=column||!at->value)throw runtime_error("invalid sparse pivot");auto inv=f.inv(at->value);for(auto&x:pivot)x.value=f.mul(x.value,inv);active[chosen]=0;live_entries-=pivot.size();for(auto x:pivot)degree[x.col]--;pivoted[column]=1;pivots.push_back(column);independent.push_back(ids[chosen]);factor_entries+=pivot.size();factors.push_back(move(pivot));auto&row=factors.back();auto affected=move(incident[column]);
  if(++epoch==0){fill(seen.begin(),seen.end(),0);epoch=1;}size_t processed=0;
  for(auto r:affected){if(!active[r]||seen[r]==epoch)continue;seen[r]=epoch;auto&old=matrix[r];auto pos=lower_bound(old.begin(),old.end(),column,[](auto x,uint32_t c){return x.col<c;});if(pos==old.end()||pos->col!=column)continue;auto factor=pos->value;vector<Entry>next;next.reserve(old.size()+row.size());size_t i=0,j=0;
   while(i<old.size()||j<row.size()){
    if(j==row.size()||(i<old.size()&&old[i].col<row[j].col)){next.push_back(old[i++]);continue;}
    if(i==old.size()||row[j].col<old[i].col){auto x=row[j++];auto value=f.sub(0,f.mul(factor,x.value));if(value){next.push_back({uint32_t(x.col),value});incident[x.col].push_back(r);degree[x.col]++;incidences++;}continue;}
    auto x=old[i++];auto value=f.sub(x.value,f.mul(factor,row[j++].value));if(value)next.push_back({uint32_t(x.col),value});else degree[x.col]--;
   }
   live_entries-=old.size();live_entries+=next.size();old=move(next);version[r]++;if(old.empty())active[r]=0;else heap.push({old.size(),r,version[r]});
   if((processed++&127)==0)check_resources();if(pivot_entry_limit&&(factor_entries>pivot_entry_limit||live_entries/2+live_entries%2>pivot_entry_limit))throw runtime_error("minimum-fill storage limit reached");
  }
  if(degree[column])throw runtime_error("sparse column incidence mismatch");
  if(incidences>max<uint64_t>(1000000,live_entries*8)&&!heap.empty()){for(auto&list:incident)vector<uint32_t>().swap(list);incidences=0;for(uint32_t r=0;r<nr;r++)if(active[r])for(auto x:matrix[r]){incident[x.col].push_back(r);incidences++;}}
 }
 e->inverse_column_order=pivots;for(uint32_t c=0;c<ncols;c++)if(!pivoted[c])e->inverse_column_order.push_back(c);for(uint32_t c=0;c<ncols;c++)e->column_order[e->inverse_column_order[c]]=c;
 for(size_t k=0;k<factors.size();k++){auto&r=factors[k];for(auto&x:r)x.col=e->column_order[x.col];sort(r.begin(),r.end(),[](auto a,auto b){return a.col<b.col;});if(r.empty()||r[0].col!=k||r[0].value!=1)throw runtime_error("nontriangular sparse factor");e->pivot[k]=k;}
 e->rows=move(factors);e->independent=move(independent);e->lower.resize(e->rows.size());e->lower_inverse.assign(e->rows.size(),1);e->nnz=factor_entries;e->ordering_initialized=true;logline("MINFILL rank="+to_string(e->rows.size())+" factor_entries="+to_string(e->nnz)+" seconds="+to_string(elapsed(started)),true);return e;
}
