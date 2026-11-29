#pragma once
// Sparse hierarchical bitmap. Each upper bit marks a nonempty word below it.
// No operation scans empty column intervals; iteration is ordered and exact.
class SparseFrontier {
 vector<vector<uint64_t>> levels;
public:
 explicit SparseFrontier(uint32_t columns){uint64_t words=(uint64_t(columns)+63)/64;while(words){levels.emplace_back(words,0);if(words==1)break;words=(words+63)/64;}}
 void clear(){for(auto&level:levels)fill(level.begin(),level.end(),uint64_t(0));}
 bool empty()const{return levels.empty()||!levels.back()[0];}
 void insert(uint32_t j){for(auto&level:levels){auto&word=level[j>>6];auto old=word;word|=uint64_t(1)<<(j&63);if(old)break;j>>=6;}}
 // Union a complete 64-column support block, maintaining the upper levels
 // once per block rather than once per coefficient.
 void insert_word(uint32_t index,uint64_t mask){
  if(!mask)return;auto&word=levels[0][index];auto old=word;word|=mask;if(old)return;
  for(size_t l=1;l<levels.size();l++){auto&upper=levels[l][index>>6];auto previous=upper;upper|=uint64_t(1)<<(index&63);if(previous)break;index>>=6;}
 }
 void erase(uint32_t j){for(auto&level:levels){auto&word=level[j>>6];word&=~(uint64_t(1)<<(j&63));if(word)break;j>>=6;}}
 uint32_t first()const{uint32_t j=0;for(size_t l=levels.size();l-->0;)j=j*64+__builtin_ctzll(levels[l][j]);return j;}
 uint32_t last()const{uint32_t j=0;for(size_t l=levels.size();l-->0;)j=j*64+63-__builtin_clzll(levels[l][j]);return j;}
 uint32_t pop_first(){
  uint32_t j=0;
  for(size_t l=levels.size();l-->0;)j=(j<<6)+uint32_t(__builtin_ctzll(levels[l][j]));
  uint32_t idx=j>>6;
  auto&w0=levels[0][idx];
  w0&=w0-1;
  if(!w0){
   for(size_t l=1;l<levels.size();l++){
    auto&wl=levels[l][idx>>6];
    wl&=~(uint64_t(1)<<(idx&63));
    if(wl)break;
    idx>>=6;
   }
  }
  return j;
 }
 uint32_t pop_last(){
  uint32_t j=0;
  for(size_t l=levels.size();l-->0;)j=(j<<6)+63u-uint32_t(__builtin_clzll(levels[l][j]));
  uint32_t idx=j>>6;
  auto&w0=levels[0][idx];
  w0^=uint64_t(1)<<(j&63);
  if(!w0){
   for(size_t l=1;l<levels.size();l++){
    auto&wl=levels[l][idx>>6];
    wl&=~(uint64_t(1)<<(idx&63));
    if(wl)break;
    idx>>=6;
   }
  }
  return j;
 }
};
