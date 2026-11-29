#pragma once
// Exact delayed reduction for F31 sparse Gaussian elimination.
// Every pivot is visited at most once in increasing column order. A stored
// coefficient therefore lies in [-900*ncols,30]. Dispatch to int64_t when
// this conservative bound does not fit int32_t; no wraparound is used.
inline bool delayed31_enabled(){auto s=getenv("HUR_F31_EAGER");return !s||string(s)=="0";}
inline bool delayed31_fits32(uint32_t n){return uint64_t(n)*900+30<=uint64_t(INT32_MAX);}
template<class Integer>class Delayed31Row {
 vector<Integer>sum;SparseFrontier pending;uint64_t operations=0;
 static uint32_t residue(Integer x){auto r=x%31;return uint32_t(r<0?r+31:r);}
public:
 explicit Delayed31Row(uint32_t n):sum(n),pending(n){}
 size_t size()const{return sum.size();}
 bool empty()const{return pending.empty();}
 void add(uint32_t col,uint32_t value){sum[col]+=Integer(value);pending.insert(col);}
 // Pending support is a superset: zeros are discarded only when visited.
 bool next(uint32_t&col,uint32_t&value){
  while(!pending.empty()){col=pending.pop_first();value=residue(sum[col]);sum[col]=0;if(value)return true;}return false;
 }
 bool next_last(uint32_t&col,uint32_t&value){while(!pending.empty()){col=pending.pop_last();value=residue(sum[col]);sum[col]=0;if(value)return true;}return false;}
 void subtract_entries(const vector<Entry>&entries,uint64_t begin,uint64_t end,uint32_t factor){
  for(uint64_t i=begin;i<end;i++){auto x=entries[i];sum[x.col]-=Integer(factor)*Integer(x.value);pending.insert(x.col);}
  if((operations+=end-begin)>1048576){check_resources();operations=0;}
 }
 void subtract(const vector<Entry>&row,uint32_t factor){
  if(row.size()<32){for(size_t k=1;k<row.size();k++){auto x=row[k];sum[x.col]-=Integer(factor)*Integer(x.value);pending.insert(x.col);}}
  else{
   size_t k=1;while(k<row.size()){
    auto block=uint32_t(row[k].col)>>6;uint64_t mask=0;
    do{auto x=row[k++];sum[x.col]-=Integer(factor)*Integer(x.value);mask|=uint64_t(1)<<(uint32_t(x.col)&63);}while(k<row.size()&&(uint32_t(row[k].col)>>6)==block);
    pending.insert_word(block,mask);
   }
  }
  if((operations+=row.size())>1048576){check_resources();operations=0;}
 }
 vector<Entry>drain(){vector<Entry>out;uint32_t col,value;while(next(col,value))out.push_back({col,value});return out;}
};
