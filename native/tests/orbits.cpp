#include "../src/platform.hpp"
#include "../src/words.hpp"
// Direct braid-orbit enumeration, independent of the minimal resolution.
int main(int argc,char**argv){try{if(argc!=3)throw runtime_error("usage: orbits D N");int d=stoi(argv[1]),n=stoi(argv[2]);partition_blocks={d};init_words(n);if(pw[n]>10000000)throw runtime_error("orbit check limited to ten million tuples");vector<uint32_t>parent(pw[n]);iota(parent.begin(),parent.end(),0);
 auto root=[&](uint32_t x){while(parent[x]!=x){parent[x]=parent[parent[x]];x=parent[x];}return x;};
 for(uint64_t w=0;w<pw[n];w++)for(int i=0;i+1<n;i++){int r=n-i-2,a=(w/pw[r+1])%alphabet,b=(w/pw[r])%alphabet;uint64_t next=int64_t(w)+int64_t(b-a)*int64_t(pw[r+1])+(int64_t(rack[b][a])-b)*int64_t(pw[r]);auto x=root(w),y=root(next);if(x!=y)parent[x]=y;}
 uint64_t whole=0,full=0;for(uint64_t w=0;w<pw[n];w++)if(root(w)==w){whole++;vector<int>vertices(d);iota(vertices.begin(),vertices.end(),0);auto vertex_root=[&](int x){while(vertices[x]!=x)x=vertices[x];return x;};uint64_t word=w;for(int i=0;i<n;i++){int a=word%alphabet;word/=alphabet;auto g=letters[a];int first=-1,last=-1;for(int j=0;j<d;j++)if(group->perms[size_t(g)*d+j]!=j){if(first<0)first=j;last=j;}vertices[vertex_root(first)]=vertex_root(last);}bool connected=true;for(int i=1;i<d;i++)connected&=vertex_root(i)==vertex_root(0);full+=connected;}
 cout<<"{\"d\":"<<d<<",\"n\":"<<n<<",\"whole_b0\":"<<whole<<",\"full_b0\":"<<full<<"}\n";
 }catch(const exception&e){cerr<<e.what()<<"\n";return 1;}}
