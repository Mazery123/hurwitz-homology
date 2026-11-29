#pragma once
#include "platform.hpp"
inline uint64_t hash_string(uint64_t h,const string&s){for(unsigned char c:s){h^=c;h*=1099511628211ull;}return h;}
inline uint64_t hash_number(uint64_t h,uint64_t x){for(int i=0;i<8;i++){h^=x&255;h*=1099511628211ull;x>>=8;}return h;}
struct BinaryWriter{
 filesystem::path path,temporary;ofstream out;vector<char>buffer;uint64_t digest=1469598103934665603ull;
 explicit BinaryWriter(filesystem::path p):path(move(p)),temporary(path.string()+".tmp"),buffer(1<<20){filesystem::create_directories(path.parent_path());out.rdbuf()->pubsetbuf(buffer.data(),buffer.size());out.open(temporary,ios::binary|ios::trunc);if(!out)throw runtime_error("cannot write checkpoint "+temporary.string());}
 void bytes(const char*p,size_t n){out.write(p,n);for(size_t i=0;i<n;i++){digest^=uint8_t(p[i]);digest*=1099511628211ull;}}
 void u64(uint64_t x){char p[8];for(int i=0;i<8;i++){p[i]=x&255;x>>=8;}bytes(p,8);}
 void var(uint64_t x){char p[10];size_t n=0;do{p[n++]=(x&127)|(x>=128?128:0);x>>=7;}while(x);bytes(p,n);}
 void text(const string&s){var(s.size());bytes(s.data(),s.size());}
 void big(const cpp_int&x){text(x.str());}
 void finish(){uint64_t saved=digest;char p[8];for(int i=0;i<8;i++){p[i]=saved&255;saved>>=8;}out.write(p,8);out.flush();if(!out)throw runtime_error("checkpoint write failed "+temporary.string());out.close();filesystem::rename(temporary,path);}
};
struct BinaryReader{
 ifstream in;vector<char>buffer;uint64_t digest=1469598103934665603ull,total=0,position=0;
 explicit BinaryReader(const filesystem::path&p):buffer(1<<20){in.rdbuf()->pubsetbuf(buffer.data(),buffer.size());in.open(p,ios::binary);if(!in)throw runtime_error("cannot read checkpoint "+p.string());total=filesystem::file_size(p);if(total<8)throw runtime_error("truncated checkpoint");}
 void bytes(char*p,size_t n){if(n>total-8-min(position,total-8))throw runtime_error("truncated checkpoint payload");in.read(p,n);if(!in)throw runtime_error("checkpoint read failed");for(size_t i=0;i<n;i++){digest^=uint8_t(p[i]);digest*=1099511628211ull;}position+=n;}
 uint64_t u64(){char p[8];bytes(p,8);uint64_t x=0;for(int i=7;i>=0;i--)x=(x<<8)|uint8_t(p[i]);return x;}
 uint64_t var(){uint64_t x=0;for(int i=0;i<10;i++){char p;bytes(&p,1);auto b=uint8_t(p);if(i==9&&b>1)throw runtime_error("invalid checkpoint integer");x|=uint64_t(b&127)<<(7*i);if(!(b&128))return x;}throw runtime_error("invalid checkpoint integer");}
 string text(){auto n=var();if(n>1048576)throw runtime_error("checkpoint string exceeds safety limit");string s(n,'\0');bytes(s.data(),n);return s;}
 cpp_int big(){cpp_int x;x.set_string(text());return x;}
 void finish(bool skip=false){if(skip){vector<char>scratch(1<<20);while(position<total-8){auto n=min<uint64_t>(scratch.size(),total-8-position);bytes(scratch.data(),n);}}
  if(position!=total-8)throw runtime_error("checkpoint has unexpected data");char p[8];in.read(p,8);uint64_t expected=0;for(int i=7;i>=0;i--)expected=(expected<<8)|uint8_t(p[i]);if(!in||expected!=digest)throw runtime_error("checkpoint checksum mismatch");}
};
