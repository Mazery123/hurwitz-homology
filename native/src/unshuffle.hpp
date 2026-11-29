#pragma once

// The transpose of the signed shuffle product, on word bases. A right-input
// letter passes all remaining left letters, conjugating them and contributing
// (-1)^(number of remaining left letters). Read a shuffle backwards by undoing
// the conjugations from the previously encountered right letters.
struct UnshuffleTerm {uint64_t left,right;int32_t value;};
using Coproduct=vector<UnshuffleTerm>;
class Unshuffle {
 unordered_map<WideKey,unique_ptr<Coproduct>,WideHash>cache;
 vector<vector<uint32_t>>inverse_rack;
 size_t entries=0,limit;
public:
 explicit Unshuffle(size_t budget=1000000):inverse_rack(rack.size(),vector<uint32_t>(rack.size())),limit(budget){
  for(size_t b=0;b<rack.size();b++)for(size_t a=0;a<rack.size();a++)inverse_rack[b][rack[b][a]]=a;
 }
 const Coproduct*get(uint64_t word,int length,int left_length){
  if(entries>limit){cache.clear();entries=0;}
  WideKey key{word_offsets[length]+word,uint64_t(left_length)};
  auto found=cache.find(key);if(found!=cache.end())return found->second.get();
  uint64_t summands=1;int smaller=min(left_length,length-left_length);for(int j=1;j<=smaller;j++)summands=summands*(length-smaller+j)/j;
  if(summands>1000000)throw runtime_error("unshuffle expansion limit reached; resume with --matrix-method columns");
  array<uint32_t,32>digits{},past_right{};uint64_t value=word;
  for(int i=length-1;i>=0;i--){digits[i]=value%alphabet;value/=alphabet;}
  auto out=make_unique<Coproduct>();out->reserve(summands);const int right_length=length-left_length;
  auto visit=[&](auto&&self,int position,int used_left,int used_right,uint64_t a,uint64_t b,int sign)->void{
   if(position==length){out->push_back({a,b,sign});if((out->size()&16383)==0)check_resources();return;}
   uint32_t letter=digits[position];
   if(used_left<left_length){uint32_t original=letter;for(int j=used_right;j-->0;)original=inverse_rack[past_right[j]][original];self(self,position+1,used_left+1,used_right,a*alphabet+original,b,sign);}
   if(used_right<right_length){past_right[used_right]=letter;int next_sign=(left_length-used_left)%2?-sign:sign;self(self,position+1,used_left,used_right+1,a,b*alphabet+letter,next_sign);}
  };
  visit(visit,0,0,0,0,0,1);
  sort(out->begin(),out->end(),[](auto&a,auto&b){return a.right!=b.right?a.right<b.right:a.left<b.left;});size_t used=0;
  for(auto t:*out){if(used&&(*out)[used-1].left==t.left&&(*out)[used-1].right==t.right)(*out)[used-1].value+=t.value;else (*out)[used++]=t;}
  size_t nonzero=0;for(size_t i=0;i<used;i++)if((*out)[i].value)(*out)[nonzero++]=(*out)[i];out->resize(nonzero);
  entries+=out->size();const Coproduct*ptr=out.get();cache.emplace(key,move(out));return ptr;
 }
};
inline Unshuffle&sector_unshuffle(){
 thread_local uint64_t epoch=UINT64_MAX;thread_local unique_ptr<Unshuffle>cache;
 if(epoch!=word_tables_epoch){cache=make_unique<Unshuffle>();epoch=word_tables_epoch;}
 return *cache;
}
