#pragma once
namespace equivariant {
// For an odd-weight D5 sector, let U(x)=2x-a fix its reflection a.
// U has order4 and U^2 is total-product conjugation, hence acts identically
// on homology. Only the +1 and -1 characters of U can contribute. Their
// complexes are defined over F31; no fourth root of unity is required.
struct ReflectionOracle:ChainOracle {
 struct Piece{shared_ptr<TranslationProjection>projection;uint32_t offset,eigen;};
 vector<Piece>pieces;array<uint32_t,4>powers{};
 const Piece*at(uint32_t i)const{for(auto&p:pieces)if(i>=p.offset&&i<p.offset+p.projection->dimension)return &p;return nullptr;}
 vector<Entry>coordinates(const Gen&cycle)const override{vector<Entry>out;for(auto&p:pieces){auto v=p.projection->coordinates(cycle);for(auto x:v)out.push_back({x.col+p.offset,x.value});}return out;}
 vector<Entry>coordinates_image(const Gen&cycle,uint32_t,uint32_t from)const override{auto p=at(from);if(!p)throw runtime_error("reflection character index mismatch");auto out=p->projection->coordinates(cycle);for(auto&x:out)x.col+=p->offset;return out;}
 bool exact_action(uint32_t h,uint32_t from,vector<Entry>&out)const override{auto p=at(from);if(!p)return false;for(int e=0;e<4;e++)if(powers[e]==h){auto f=p->projection->context->f;uint32_t value=1;for(int i=0;i<e;i++)value=f.mul(value,p->eigen);out={{from,value}};return true;}return false;}
 bool protected_summand(uint32_t)const override{return true;}
 vector<uint32_t>section_group()const override{vector<uint32_t>out(powers.begin(),powers.end());sort(out.begin(),out.end());return out;}
};
inline bool reflection_chain_generator(const Automorphisms&aut,int sector,uint32_t&generator){
 if(group_family!=GroupFamily::dihedral||group->degree!=5||sector<5)return false;int a=sector-5;
 for(uint32_t h=0;h<aut.size;h++){bool found=true;for(int x=0;x<5;x++)found&=aut.letter[h][x]==uint32_t((2*x+5-a)%5);if(found){generator=h;return true;}}return false;
}
inline SectorResult reflection_chains(const EquivariantState&state,const Automorphisms&aut,int n,int s,int cutoff,Field f,uint32_t generator,bool need_projection=false){
 auto started=Clock::now();map<int,vector<Gen>>lifts;map<int,shared_ptr<ReflectionOracle>>oracles;
 for(int sign=0;sign<2;sign++){
  auto eigen=sign?f.p-1:1;auto context=make_shared<ProductContext>(state,aut,f,generator,4,eigen);auto stages=translation_character(context,n,s,cutoff,sign,false,need_projection);
  for(auto&stage:stages){auto&out=lifts[stage.p];auto&oracle=oracles[stage.p];if(!oracle){oracle=make_shared<ReflectionOracle>();for(int e=0;e<4;e++)oracle->powers[e]=context->powers[e];}oracle->pieces.push_back({stage.projection,uint32_t(out.size()),eigen});for(auto&g:stage.lifts)out.push_back(move(g));}
 }
 SectorResult out;out.beta.assign(cutoff+1,0);if(symmetry_trace)symmetry_trace->clear();for(auto&[p,cycles]:lifts){out.beta[n-p]=cycles.size();SymStage stage{p,n,s,{},{},0,{}};stage.oracle=oracles[p];if(symmetry_trace)symmetry_trace->push_back(move(stage));for(auto&g:cycles)out.qgens.push_back(move(g));}
 logline("REFLECTION_CHAINS n="+to_string(n)+" sector="+to_string(s)+" cycles="+to_string(out.qgens.size())+" seconds="+to_string(elapsed(started)),true);return out;
}
} // namespace equivariant
