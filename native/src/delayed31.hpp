#pragma once
// Exact delayed reduction for F31 sparse Gaussian elimination.
// Every pivot is visited at most once in increasing column order. A stored
// coefficient therefore lies in [-900*ncols,30]. Dispatch to int64_t when
// this conservative bound does not fit int32_t; no wraparound is used.
inline bool delayed31_enabled(){auto s=getenv("HUR_F31_EAGER");return !s||string(s)=="0";}
inline bool delayed31_fits32(uint32_t n){return uint64_t(n)*900+30<=uint64_t(INT32_MAX);}
template<class Integer>class Delayed31Row {
 vector<Integer>sum;SparseFrontier pending;uint64_t operations=0,row_ops=0;
 uint32_t cursor=0,last_col=UINT32_MAX;
 bool dense=false,allow_dense=false;
 uint64_t dense_threshold=UINT64_MAX;
 static uint32_t residue(Integer x){auto r=x%31;return uint32_t(r<0?r+31:r);}
public:
 explicit Delayed31Row(uint32_t n):sum(n),pending(n),allow_dense(n>0&&n<=262144),dense_threshold(max<uint64_t>(512,uint64_t(n)/16)){}
 size_t size()const{return sum.size();}
 bool empty()const{return !dense&&pending.empty();}
 void add(uint32_t col,uint32_t value){sum[col]+=Integer(value);if(!dense)pending.insert(col);}
 void load(const vector<Entry>&input,bool original,const vector<uint32_t>&column_order){
  if(input.empty())return;
  if(allow_dense&&!original&&input.size()>=max<size_t>(256,sum.size()/32)){
   dense=true;cursor=input[0].col;last_col=UINT32_MAX;row_ops=input.size();
   Integer* __restrict s=sum.data();
   for(auto x:input)s[x.col]=Integer(x.value);
   return;
  }
  if(original){for(auto x:input)add(column_order[x.col],x.value);}
  else{for(auto x:input)add(x.col,x.value);}
 }
 // Pending support is a superset: zeros are discarded only when visited.
 bool next(uint32_t&col,uint32_t&value){
  if(dense){
   const uint32_t n=uint32_t(sum.size());
   Integer* __restrict s=sum.data();
   while(cursor<n){
    while(cursor+4<=n&&!(s[cursor]|s[cursor+1]|s[cursor+2]|s[cursor+3]))cursor+=4;
    if(cursor>=n)break;
    Integer v=s[cursor];
    if(v){
     s[cursor]=0;uint32_t c=cursor++;
     value=residue(v);
     if(value){col=c;last_col=c;return true;}
    }else cursor++;
   }
   dense=false;last_col=UINT32_MAX;row_ops=0;return false;
  }
  while(!pending.empty()){col=pending.pop_first();auto s=sum[col];sum[col]=0;if(!s)continue;value=residue(s);if(value){last_col=col;return true;}}
  last_col=UINT32_MAX;row_ops=0;return false;
 }
 bool next_last(uint32_t&col,uint32_t&value){while(!pending.empty()){col=pending.pop_last();auto s=sum[col];sum[col]=0;if(!s)continue;value=residue(s);if(value)return true;}return false;}
 void subtract_entries(const vector<Entry>&entries,uint64_t begin,uint64_t end,uint32_t factor){
  Integer f=Integer(factor);
  const Entry*p=entries.data();
  uint64_t i=begin;
  while(i<end){
   auto block=uint32_t(p[i].col)>>6;uint64_t mask=0;
   do{auto x=p[i++];sum[x.col]-=f*Integer(x.value);mask|=uint64_t(1)<<(uint32_t(x.col)&63);}while(i<end&&(uint32_t(p[i].col)>>6)==block);
   pending.insert_word(block,mask);
  }
  if((operations+=end-begin)>1048576){check_resources();operations=0;}
 }
 void subtract(const vector<Entry>&row,uint32_t factor){
  Integer f=Integer(factor);
  const size_t n=row.size();
  const Entry* __restrict p=row.data();
  Integer* __restrict s=sum.data();
  if(!dense&&allow_dense&&(row_ops+=n)>=dense_threshold){
   dense=true;cursor=last_col+1;pending.clear();
  }
  if(dense){
   size_t k=1;
   for(;k+3<n;k+=4){
    auto x0=p[k],x1=p[k+1],x2=p[k+2],x3=p[k+3];
    s[x0.col]-=f*Integer(x0.value);
    s[x1.col]-=f*Integer(x1.value);
    s[x2.col]-=f*Integer(x2.value);
    s[x3.col]-=f*Integer(x3.value);
   }
   for(;k<n;k++){auto x=p[k];s[x.col]-=f*Integer(x.value);}
  }else if(n<8){
   for(size_t k=1;k<n;k++){auto x=p[k];s[x.col]-=f*Integer(x.value);pending.insert(x.col);}
  }else{
   size_t k=1;while(k<n){
    auto block=uint32_t(p[k].col)>>6;uint64_t mask=0;
    do{auto x=p[k++];s[x.col]-=f*Integer(x.value);mask|=uint64_t(1)<<(uint32_t(x.col)&63);}while(k<n&&(uint32_t(p[k].col)>>6)==block);
    pending.insert_word(block,mask);
   }
  }
  if((operations+=n)>1048576){check_resources();operations=0;}
 }
 void drain_into(vector<Entry>&out){uint32_t col,value;while(next(col,value))out.push_back({col,value});}
 vector<Entry>drain(){vector<Entry>out;drain_into(out);return out;}
};
