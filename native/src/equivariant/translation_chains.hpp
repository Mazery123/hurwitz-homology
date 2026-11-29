#pragma once
namespace equivariant {
// A basis of C_chi consists of coefficient words whose first reflection is0.
// P_chi(T^t v)=lambda^t v and I_chi(v)=1/5 sum lambda^-t T^t v.
// Thus P I=id and d_chi=P d I. All generator action matrices are included.
struct TranslationBasis {
 Basis full;int weight;vector<uint32_t>ids;vector<int32_t>reduced;
 TranslationBasis(const vector<Gen>&gs,int q,int n,int s,bool empty=false):full(gs,q,n,s),weight(n),reduced(full.size,-1){
  if(empty)return;
  for(auto b:full.blocks)for(uint32_t j=0;j<b.size;j++){auto word=sector_word(b.r,b.s,j);if(word<pw[b.r-1]){reduced[b.offset+j]=ids.size();ids.push_back(b.offset+j);}}
  if(ids.size()*5!=full.size)throw runtime_error("translation chain basis dimension mismatch");
 }
};
struct ReducedChainContext {
 const EquivariantState&state;const Automorphisms&aut;Field f;
 ReducedChainContext(const EquivariantState&s,const Automorphisms&a,Field field):state(s),aut(a),f(field){}
 virtual shared_ptr<TranslationBasis>basis(int q,int n,int s)=0;
 virtual vector<Entry>project(const Gen&,const TranslationBasis&,int)const=0;
 virtual Gen lift(const vector<Entry>&,const TranslationBasis&,int,int,int)const=0;
 virtual vector<vector<Entry>>matrix(const TranslationBasis&,const TranslationBasis&,int,const vector<uint32_t>&)const=0;
 virtual~ReducedChainContext()=default;
};
// Share an action on an entire generator module instead of expanding a new
// coefficient vector for every generator. The view relabels its existing
// representation column lazily; all retained data is immutable during a solve.
struct ModuleActions {
 struct Transport{uint32_t position,index;};
 struct View{
  uint32_t unit=0;const vector<Entry>*column=nullptr;const vector<uint32_t>*ids=nullptr;
  struct Iterator{const View*view;size_t at;Entry operator*()const{if(!view->column)return {view->unit,1};auto x=(*view->column)[at];return {(*view->ids)[x.col],x.value};}Iterator&operator++(){at++;return *this;}bool operator!=(const Iterator&other)const{return at!=other.at;}};
  Iterator begin()const{return {this,0};}Iterator end()const{return {this,column?column->size():1};}
 };
 const EquivariantState*state=nullptr;vector<vector<vector<Transport>>>table;
 void initialize(const EquivariantState&s,const Automorphisms&a,const vector<uint32_t>&powers){
  state=&s;table.resize(powers.size());progress_phase("shared generator action modules",s.modules.size()*powers.size());
  for(size_t e=1;e<powers.size();e++){table[e].resize(s.modules.size());for(size_t i=0;i<s.modules.size();i++){
   if((i&31)==0){check_resources();progress_count(e*s.modules.size()+i);}auto&m=s.modules[i];table[e][i].resize(m.sectors.size());
   for(uint32_t p=0;p<m.sectors.size();p++){auto destination=a.sector[powers[e]][m.sectors[p]];auto next=m.position(destination);auto h=a.mul(a.inverse[m.section[next]],a.mul(powers[e],m.section[p]));auto hi=m.stabilizer_index[h];if(hi<0)throw runtime_error("shared action left the generator stabilizer");table[e][i][p]={next,uint32_t(hi)};}
  }}
 }
 struct Power{const ModuleActions*self;size_t e;View operator[](uint32_t gid)const{auto owner=self->state->owners[gid];if(!e||owner.orbit<0)return {gid};auto t=self->table[e][owner.orbit][owner.position];auto&m=self->state->modules[owner.orbit];return {0,&m.matrices[t.index][owner.index],&m.ids[t.position]};}};
 Power operator[](size_t e)const{return {this,e};}
};
struct TranslationContext:ReducedChainContext {
 array<uint32_t,5>minus{};array<uint32_t,4>dilation{};ModuleActions actions,dilation_actions;
 TranslationContext(const EquivariantState&s,const Automorphisms&a,Field field):ReducedChainContext(s,a,field){
  if(f.p!=31||alphabet!=5)throw runtime_error("translation continuation prototype requires D5 over F31");
  for(int t=0;t<5;t++){
   bool found=false;for(uint32_t h=0;h<aut.size;h++){bool matches=true;for(int x=0;x<5;x++)matches&=aut.letter[h][x]==uint32_t((x+5-t)%5);if(matches){minus[t]=h;found=true;break;}}
   if(!found)throw runtime_error("missing reflection translation");
  }
  actions.initialize(state,aut,vector<uint32_t>(minus.begin(),minus.end()));
  bool found=false;for(uint32_t h=0;h<aut.size;h++){bool matches=true;for(int x=0;x<5;x++)matches&=aut.letter[h][x]==uint32_t(2*x%5);if(matches){dilation[1]=h;found=true;break;}}if(!found)throw runtime_error("translation character transport needs the affine D5 action");for(int e=2;e<4;e++)dilation[e]=aut.mul(dilation[1],dilation[e-1]);dilation_actions.initialize(state,aut,vector<uint32_t>(dilation.begin(),dilation.end()));
 }
 shared_ptr<TranslationBasis>basis(int q,int n,int s)override{return make_shared<TranslationBasis>(state.chain.gs,q,n,s);}
 uint32_t power(int character,int exponent)const{uint32_t result=1;for(int i=0;i<(character*exponent)%5;i++)result=f.mul(result,16);return result;}
 vector<Entry>dilate(const vector<Entry>&v,const TranslationBasis&b,int exponent)const{
  if(!exponent)return v;vector<Entry>out;for(auto x:v){auto [gid,word]=b.full.decode(b.ids[x.col]);int r=b.weight-state.chain.gs[gid].w;auto mapped=aut.word(dilation[exponent],word,r);for(auto image:dilation_actions[exponent][gid]){if(b.full.offset[image.col]<0)throw runtime_error("dilation left the reduced chain degree");auto full=uint32_t(b.full.offset[image.col])+word_index[r][mapped];auto reduced=b.reduced.at(full);if(reduced<0)throw runtime_error("dilation did not preserve the canonical prefix");auto value=f.mul(x.value,image.value);if(value)out.push_back({uint32_t(reduced),value});}}
  sort(out.begin(),out.end(),[](auto a,auto b){return a.col<b.col;});size_t count=0;for(auto x:out){if(count&&out[count-1].col==x.col)out[count-1].value=f.add(out[count-1].value,x.value);else out[count++]=x;}size_t nonzero=0;for(size_t i=0;i<count;i++)if(out[i].value)out[nonzero++]=out[i];out.resize(nonzero);return out;
 }
 vector<Entry>project(const Gen&cycle,const TranslationBasis&basis,int ch)const{
  vector<Entry>out;
  for(auto term:cycle.d){int r=cycle.w-state.chain.gs[term.target].w,t=term.word/pw[r-1];auto word=aut.word(minus[t],term.word,r);auto value=f.mul(term.residue,power(ch,t));
   for(auto image:actions[t][term.target]){if(basis.full.offset[image.col]<0)throw runtime_error("translation projection left chain degree");auto full=uint32_t(basis.full.offset[image.col])+word_index[r][word];auto coordinate=basis.reduced.at(full);if(coordinate<0)throw runtime_error("translation projection did not normalize the prefix");auto v=f.mul(value,image.value);if(v)out.push_back({uint32_t(coordinate),v});}
  }
  sort(out.begin(),out.end(),[](auto a,auto b){return a.col<b.col;});size_t used=0;for(auto x:out){if(used&&out[used-1].col==x.col)out[used-1].value=f.add(out[used-1].value,x.value);else out[used++]=x;}size_t nonzero=0;for(size_t i=0;i<used;i++)if(out[i].value)out[nonzero++]=out[i];out.resize(nonzero);return out;
 }
 Gen lift(const vector<Entry>&v,const TranslationBasis&basis,int ch,int p,int s)const{
  Gen out{p,basis.weight,s,{}};auto scale=f.inv(5);
  for(auto x:v){auto [gid,word]=basis.full.decode(basis.ids.at(x.col));int r=basis.weight-state.chain.gs[gid].w;
   for(int t=0;t<5;t++){int inv=(5-t)%5;auto mapped=aut.word(minus[inv],word,r);auto coefficient=f.mul(f.mul(x.value,scale),power(ch,inv));for(auto image:actions[inv][gid]){auto value=f.mul(coefficient,image.value);if(value)out.d.push_back({image.col,mapped,value});}}
  }
  normalize(out,f);return out;
 }
 vector<vector<Entry>>matrix(const TranslationBasis&a,const TranslationBasis&b,int ch,const vector<uint32_t>&selected)const{
  hur_profile::Scope profile(hur_profile::matrix);
  vector<int32_t>keep(b.ids.size(),-1);for(uint32_t i=0;i<selected.size();i++)keep[selected[i]]=i;auto&gs=state.chain.gs;
  auto rows=ordered_matrix_columns(a.ids.size(),selected.size(),"reduced chain differential",f,[&](uint32_t col,auto emit){auto&sh=sector_shuffle();auto [gid,word]=a.full.decode(a.ids[col]);auto&g=gs[gid];int r=a.weight-g.w;
   for(auto term:boundary_terms(gs,gid)){int length=g.w-gs[term.target].w;for(auto product:*sh.get(word,r,term.word,length)){
    int total=r+length,t=product.word/pw[total-1];auto normalized=aut.word(minus[t],product.word,total);auto value=f.mul(f.mul(term.residue,f.fromint(product.value)),power(ch,t));if(!value)continue;
    for(auto image:actions[t][term.target]){if(b.full.offset[image.col]<0)throw runtime_error("reduced chain differential left the strip");auto coordinate=uint32_t(b.full.offset[image.col])+word_index[total][normalized];auto reduced=b.reduced.at(coordinate);if(reduced<0)throw runtime_error("reduced chain coordinate mismatch");auto row=keep[reduced];if(row>=0)emit(uint32_t(row),f.mul(value,image.value));}
   }}
  });
  return rows;
 }
};
struct TranslationProjection {
 shared_ptr<ReducedChainContext>context;shared_ptr<TranslationBasis>basis;int character;uint32_t dimension;
 vector<vector<Entry>>columns;vector<vector<vector<Entry>>>dilation_rep;
 vector<Entry>from_vector(const vector<Entry>&v)const{if(columns.empty()&&dimension)throw runtime_error("unneeded homology projection was deliberately omitted");vector<uint32_t>sum(dimension);for(auto x:v)for(auto c:columns[x.col])sum[c.col]=context->f.add(sum[c.col],context->f.mul(x.value,c.value));vector<Entry>out;for(uint32_t i=0;i<sum.size();i++)if(sum[i])out.push_back({i,sum[i]});return out;}
 vector<Entry>coordinates(const Gen&cycle)const{
  return from_vector(context->project(cycle,*basis,character));
 }
};
struct TranslationOracle:ChainOracle {
 struct Piece{shared_ptr<TranslationProjection>projection;uint32_t back,offset,character=0;};
 vector<Piece>pieces;bool induced_translation=false;
 vector<Entry>coordinates(const Gen&cycle)const override{
  vector<Entry>out;for(auto&piece:pieces){auto&ctx=*piece.projection->context;Gen mapped;if(piece.back)mapped=transform(cycle,piece.back,ctx.state,ctx.aut,ctx.f);auto v=piece.projection->coordinates(piece.back?mapped:cycle);for(auto x:v)out.push_back({x.col+piece.offset,x.value});}return out;
 }
 const Piece*piece_at(uint32_t i)const{for(auto&piece:pieces)if(i>=piece.offset&&i<piece.offset+piece.projection->dimension)return &piece;return nullptr;}
 uint32_t image_character(uint32_t h,uint32_t character)const{auto&a=pieces[0].projection->context->aut;int u=(a.letter[h][1]+5-a.letter[h][0])%5,inv=1;while(inv<5&&u*inv%5!=1)inv++;if(inv==5)throw runtime_error("nonaffine character transport");return character*inv%5;}
 vector<Entry>coordinates_image(const Gen&cycle,uint32_t h,uint32_t from)const override{
  if(!induced_translation)return coordinates(cycle);auto source=piece_at(from);if(!source)throw runtime_error("character source index mismatch");auto character=image_character(h,source->character);
  for(auto&piece:pieces)if(piece.character==character){auto&ctx=*piece.projection->context;Gen mapped;if(piece.back)mapped=transform(cycle,piece.back,ctx.state,ctx.aut,ctx.f);auto out=piece.projection->coordinates(piece.back?mapped:cycle);for(auto&x:out)x.col+=piece.offset;return out;}throw runtime_error("character image summand is missing");
 }
 bool exact_action(uint32_t h,uint32_t from,vector<Entry>&out)const override{
  if(!induced_translation)return false;auto source=piece_at(from);if(!source)throw runtime_error("character action index mismatch");auto&ctx=*source->projection->context;auto v=ctx.aut.letter[h][0];auto u=(ctx.aut.letter[h][1]+5-v)%5;
  if(!source->character){if(!source->projection->dilation_rep.empty()){int e=0,power=1;while(e<4&&power!=int(u)){power=power*2%5;e++;}if(e==4)throw runtime_error("dilation character index mismatch");out=source->projection->dilation_rep[e][from-source->offset];for(auto&x:out)x.col+=source->offset;return true;}if(u==1){out={{from,1}};return true;}return false;}
  auto character=image_character(h,source->character);for(auto&piece:pieces)if(piece.character==character){uint32_t value=1;for(uint32_t i=0;i<(character*v)%5;i++)value=ctx.f.mul(value,16);out={{piece.offset+from-source->offset,value}};return true;}throw runtime_error("induced character target is missing");
 }
 bool protected_summand(uint32_t i)const override{auto p=piece_at(i);return induced_translation&&p&&(p->character||!p->projection->dilation_rep.empty());}
 vector<uint32_t>section_group()const override{if(!induced_translation)return {0};auto&a=pieces[0].projection->context->aut;bool full=true;for(auto&p:pieces)if(!p.character&&p.projection->dilation_rep.empty())full=false;vector<uint32_t>out;for(uint32_t h=0;h<a.size;h++)if(full||(a.letter[h][1]+5-a.letter[h][0])%5==1)out.push_back(h);return out;}
};
struct TranslationStage {int p;vector<Gen>lifts;shared_ptr<TranslationProjection>projection;vector<vector<Entry>>reduced_lifts;};
inline vector<TranslationStage>translation_character(shared_ptr<ReducedChainContext>context,int n,int s,int cutoff,int character,bool defer=false,bool need_projection=true){
 auto started=Clock::now();logline("CHARACTER_BEGIN n="+to_string(n)+" sector="+to_string(s)+" character="+to_string(character),true);
 auto&gs=context->state.chain.gs;auto f=context->f;int first=max(1,n-cutoff),q0=first-1;map<int,shared_ptr<TranslationBasis>>bases;
 for(int q=max(0,q0-1);q<n;q++)bases[q]=context->basis(q,n,s);
 if(getenv("HUR_VERIFY_CHAIN_TRANSFER")){uint64_t checked=0;for(auto&[q,b]:bases)for(uint32_t i=0;i<b->ids.size();i++){if((checked++&127)==0)check_resources();auto v=context->lift(vector<Entry>{{i,1}},*b,character,q+1,s);auto projected=context->project(v,*b,character);if(projected.size()!=1||projected[0].col!=i||projected[0].value!=1)throw runtime_error("chain projection/lift identity failed");}logline("CHAIN_TRANSFER_IDENTITY checked="+to_string(checked),true);}
 auto at=[&](int q)->TranslationBasis&{return *bases.at(q);};vector<uint32_t>free(at(q0).ids.size());iota(free.begin(),free.end(),0);shared_ptr<Echelon>previous;
 if(q0>0){vector<uint32_t>rows(at(q0-1).ids.size());iota(rows.begin(),rows.end(),0);auto matrix=context->matrix(at(q0),at(q0-1),character,rows);
  if(getenv("HUR_TRANSLATION_MINFILL")||getenv("HUR_REDUCED_MINFILL"))previous=minfill_initial_space(move(matrix),rows,at(q0).ids.size(),f);
  else{previous=make_shared<Echelon>(f,at(q0).ids.size());vector<uint32_t>order;for(uint32_t i=0;i<matrix.size();i++)if(!matrix[i].empty())order.push_back(i);stable_sort(order.begin(),order.end(),[&](auto a,auto b){return matrix[a].size()<matrix[b].size();});vector<uint8_t>selected(matrix.size());certify_initial_space(*previous,matrix,order,selected);}
  free=previous->freecols();previous->dependencies();
 }
 vector<TranslationStage>result;
 for(int p=first;p<=n&&p<=resolution_degree_cap;p++){
  shared_ptr<Echelon>current;vector<uint32_t>independent;
  if(p<n){auto phase=Clock::now();auto matrix=context->matrix(at(p),at(p-1),character,free);if(!need_projection&&getenv("HUR_REDUCED_MINFILL_CURRENT"))current=minfill_initial_space(move(matrix),free,at(p).ids.size(),f);else{current=make_shared<Echelon>(f,at(p).ids.size());current->capture_quotient=need_projection;current->eliminate(matrix,free,"reduced chain cancellation");}independent=current->independent;logline("REDUCED_BOUNDARY n="+to_string(n)+" sector="+to_string(s)+" character="+to_string(character)+" q="+to_string(p)+" rows="+to_string(free.size())+" columns="+to_string(at(p).ids.size())+" rank="+to_string(current->rows.size())+" entries="+to_string(current->nnz)+" seconds="+to_string(elapsed(phase)),true);}
  vector<uint8_t>used(at(p-1).ids.size());for(auto i:independent)used[i]=1;vector<uint32_t>surviving;for(auto i:free)if(!used[i])surviving.push_back(i);
  if(!surviving.empty()){
   auto projection=make_shared<TranslationProjection>();projection->context=context;projection->basis=bases.at(p-1);projection->character=character;projection->dimension=surviving.size();
   if(need_projection){projection->columns.resize(at(p-1).ids.size());vector<int32_t>homology(at(p-1).ids.size(),-1);for(uint32_t i=0;i<surviving.size();i++)homology[surviving[i]]=i;
    if(current){auto q=current->row_quotient();if(q->generators.size()!=surviving.size())throw runtime_error("reduced chain quotient dimension mismatch");for(size_t i=0;i<q->generators.size();i++){auto h=homology.at(q->generators[i]);if(h<0)throw runtime_error("reduced chain homology basis mismatch");for(auto x:q->functionals[i])projection->columns[x.col].push_back({uint32_t(h),x.value});}}
    else for(auto i:surviving)projection->columns[i].push_back({uint32_t(homology[i]),1});
   }
   TranslationStage stage{p,{},projection};progress_phase("lifting reduced homology to source chains",surviving.size());
   if(defer)stage.reduced_lifts.resize(surviving.size());else stage.lifts.resize(surviving.size());atomic<size_t>done{0};auto slot=current_progress;
   parallel_for(surviving.size(),getenv("HUR_SPARSE_BITMAP")?internal_workers():1,[&](size_t i){auto v=previous?previous->lift(surviving[i]):vector<Entry>{{surviving[i],1}};if(defer)stage.reduced_lifts[i]=move(v);else stage.lifts[i]=context->lift(v,at(p-1),character,p,s);auto count=++done;if(slot&&(count&31)==0){lock_guard<mutex>l(slot->guard);slot->done=count;}});
   result.push_back(move(stage));
  }
  previous.reset();if(current){vector<vector<Entry>>().swap(current->lower);vector<pair<uint32_t,vector<Entry>>>().swap(current->dependent_rows);vector<uint32_t>().swap(current->lower_inverse);free=current->freecols();current->dependencies();previous=move(current);}
 }
 uint64_t count=0;for(auto&stage:result)count+=stage.projection->dimension;logline("CHARACTER_END n="+to_string(n)+" sector="+to_string(s)+" character="+to_string(character)+" cycles="+to_string(count)+" seconds="+to_string(elapsed(started)),true);return result;
}
inline void equivariant_reduced_section(TranslationStage&stage,const TranslationContext&context){
 auto f=context.f;auto&basis=*stage.projection->basis;auto dimension=stage.projection->dimension;array<vector<vector<Entry>>,4>images;vector<vector<vector<Entry>>>rep(4,vector<vector<Entry>>(dimension));for(uint32_t i=0;i<dimension;i++)rep[0][i]={{i,1}};
 progress_phase("equivariant section in the reduced complex",dimension*3);
 for(int e=1;e<4;e++){images[e].resize(dimension);for(uint32_t i=0;i<dimension;i++){if((i&31)==0){check_resources();progress_count((e-1)*dimension+i);}images[e][i]=context.dilate(stage.reduced_lifts[i],basis,e);if(e==1)rep[e][i]=stage.projection->from_vector(images[e][i]);else rep[e][i]=apply_matrix(rep[1],rep[e-1][i],f);}}
 for(uint32_t i=0;i<dimension;i++){auto identity=apply_matrix(rep[1],rep[3][i],f);if(identity.size()!=1||identity[0].col!=i||identity[0].value!=1)throw runtime_error("reduced dilation action does not have order four");}
 vector<vector<Entry>>averaged(dimension);vector<uint8_t>sum(basis.ids.size());auto scale=f.inv(4);
 for(uint32_t i=0;i<dimension;i++){
  if((i&15)==0){check_resources();progress_count(i);}fill(sum.begin(),sum.end(),0);
  for(int e=0;e<4;e++)for(auto coefficient:rep[(4-e)%4][i]){auto&v=e?images[e][coefficient.col]:stage.reduced_lifts[coefficient.col];for(auto x:v)sum[x.col]=f.add(sum[x.col],f.mul(coefficient.value,x.value));}
  auto&out=averaged[i];for(uint32_t j=0;j<sum.size();j++)if(sum[j])out.push_back({j,f.mul(sum[j],scale)});auto coordinate=stage.projection->from_vector(out);if(coordinate.size()!=1||coordinate[0].col!=i||coordinate[0].value!=1)throw runtime_error("reduced equivariant section changed homology coordinates");
 }
 stage.reduced_lifts=move(averaged);stage.projection->dilation_rep=move(rep);
}
inline SectorResult translation_chains(const EquivariantState&state,const Automorphisms&aut,int n,int s,int cutoff,Field f,bool reference=false){
 auto started=Clock::now();auto context=make_shared<TranslationContext>(state,aut,f);map<int,vector<Gen>>lifts;map<int,shared_ptr<TranslationOracle>>oracles;
 for(int ch=0;ch<=(s==0?1:0);ch++){
  auto stages=translation_character(context,n,s,cutoff,ch,true,!ch||reference);
  for(auto&stage:stages){auto&output=lifts[stage.p];auto&oracle=oracles[stage.p];if(!oracle){oracle=make_shared<TranslationOracle>();oracle->induced_translation=s==0;}
   if(!ch&&s==0)equivariant_reduced_section(stage,*context);
   int copies=ch?4:1;for(int copy=0;copy<copies;copy++){
    uint32_t forward=0;if(ch){int character=copy+1,u=1;while((u*character)%5!=1)u++;bool found=false;for(uint32_t h=0;h<aut.size;h++){bool matches=true;for(int x=0;x<5;x++)matches&=aut.letter[h][x]==uint32_t(u*x%5);if(matches){forward=h;found=true;break;}}if(!found)throw runtime_error("missing character transport dilation");}
    oracle->pieces.push_back({stage.projection,aut.inverse[forward],uint32_t(output.size()),uint32_t(ch?copy+1:0)});
    int exponent=0;while(exponent<4&&context->dilation[exponent]!=forward)exponent++;if(exponent==4)throw runtime_error("missing reduced character transport");for(auto&v:stage.reduced_lifts){auto transported=context->dilate(v,*stage.projection->basis,exponent);output.push_back(context->lift(transported,*stage.projection->basis,ch?copy+1:0,stage.p,s));}
   }
  }
 }
 SectorResult out;out.beta.assign(cutoff+1,0);if(symmetry_trace)symmetry_trace->clear();
 for(auto&[p,cycles]:lifts){out.beta[n-p]=cycles.size();SymStage stage{p,n,s,{},{},0,{}};stage.oracle=oracles[p];if(symmetry_trace)symmetry_trace->push_back(move(stage));
  for(auto&g:cycles)out.qgens.push_back(move(g));
 }
 logline("TRANSLATION_CHAINS n="+to_string(n)+" sector="+to_string(s)+" complexes="+to_string(s==0?2:1)+" cycles="+to_string(out.qgens.size())+" seconds="+to_string(elapsed(started)),true);return out;
}
} // namespace equivariant
