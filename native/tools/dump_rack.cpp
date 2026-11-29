// Print a catalog instance as a rack table: size m, then rows x with entries x^y = y^-1 x y.
#include "../src/platform.hpp"
#include "../src/finite_groups.hpp"
int main(int argc,char**argv){
 if(argc<2){cerr<<"usage: dump_rack INSTANCE\n";return 2;}
 auto g=finite_groups::build(argv[1]);auto&L=g.letters;
 cout<<L.size()<<"\n";
 for(auto x:L){for(size_t j=0;j<L.size();j++){auto z=g.conjugate(g.inverse[L[j]],x);cout<<(j?" ":"")<<(lower_bound(L.begin(),L.end(),z)-L.begin());}cout<<"\n";}
}
