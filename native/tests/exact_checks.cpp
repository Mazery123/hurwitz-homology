#include "../src/engine.hpp"
int main(){try{
 // A rejected later pivot profile must not partially modify the CRT state.
 vector<CrtCycle>old{{1,2,0,0,{{0,cpp_int(1)}}},{1,2,0,1,{{1,cpp_int(1)}}}};
 SectorResult incoming;incoming.cycles={{1,2,0,0,{{0,2}}},{1,2,0,2,{{2,3}}}};
 if(merge_crt(old,cpp_int(7),vector<SectorResult>{incoming},Field{11})||old[0].v[0].second!=1||old[1].v[0].second!=1)throw runtime_error("bad prime altered CRT data");
 incoming.cycles[1].free=1;incoming.cycles[1].v={{1,3}};
 if(!merge_crt(old,cpp_int(7),vector<SectorResult>{incoming},Field{11}))throw runtime_error("valid CRT merge rejected");
 for(size_t i=0;i<old.size();i++)if(old[i].v[0].second%7!=1||old[i].v[0].second%11!=int(i+2))throw runtime_error("CRT congruences failed");
 partition_blocks={3};init_words(5);vector<Gen>gs{{0,0,0,{}}};for(int a=0;a<alphabet;a++)gs.push_back({1,1,int(letters[a]),{{0,uint64_t(a),cpp_int(1),0}}});
 int a=0,b=1,c=rack[b][a];Gen cycle{2,2,int(group_mul[letters[a]][letters[b]]),{{uint32_t(b+1),uint64_t(a),cpp_int(1),0},{uint32_t(c+1),uint64_t(b),cpp_int(1),0},{uint32_t(a+1),uint64_t(c),cpp_int(1),0}}};
 ExactVerifier cached(gs);Shuffle shuffle;if(!cached.check(cycle)||!verify_one(gs,cycle,shuffle,true))throw runtime_error("exact cancellation check failed");
 auto wrong=cycle;wrong.d[0].value=2;if(cached.check(wrong)||verify_one(gs,wrong,shuffle,true))throw runtime_error("noncycle was certified");
 CycleRejectionFilter filter(gs),uncached_filter(gs,0);
 if(!filter.may_be_cycle(cycle)||filter.may_be_cycle(wrong))throw runtime_error("rejection filter cancellation check failed");
 // A residual divisible by 1009 deliberately passes BOTH sketches. Acceptance
 // must still fail the unchanged exact check.
 auto collision=wrong;for(auto&t:collision.d)t.value*=1009;
 if(!filter.may_be_cycle(collision)||cached.check(collision))throw runtime_error("a sketch collision bypassed exact verification");
 for(auto&g:gs)for(auto&t:g.d)t.residue=777;
 if(!filter.may_be_cycle(cycle)||filter.may_be_cycle(wrong))throw runtime_error("filter read active-prime residues");
 // Multiplication by coefficient words supplies genuine cycles at several
 // weights and sectors. Perturb each and compare with the full verifier.
 size_t tested=0;
 for(int r=0;r<=3;r++)for(uint64_t word=0;word<pw[r];word++){
  Gen lifted{cycle.p,cycle.w+r,int(group_mul[boundary[r][word]][cycle.s]),{}};
  for(auto&t:cycle.d)for(auto x:*shuffle.get(word,r,t.word,1))lifted.d.push_back({t.target,x.word,t.value*x.value,123});
  if(!verify_one(gs,lifted,shuffle,true)||!cached.check(lifted)||!filter.may_be_cycle(lifted)||!uncached_filter.may_be_cycle(lifted))throw runtime_error("filter rejected an exact word multiple");
  for(auto&t:lifted.d){auto bad=lifted;bad.d[&t-lifted.d.data()].value+=1;bool exact=verify_one(gs,bad,shuffle,true);
   if(exact&&(!filter.may_be_cycle(bad)||!uncached_filter.may_be_cycle(bad)))throw runtime_error("filter false rejection");
   if(!filter.may_be_cycle(bad)&&verify_one(gs,bad,shuffle,false))throw runtime_error("sketch disagreed with full mod-1009 boundary");tested++;
  }
 }
 if(!filter.hits||uncached_filter.used)throw runtime_error("filter cache limit/hits failed");
 // Large exact source coefficients exercise reduction of Term::value.
 auto large_source=gs;for(auto&g:large_source)for(auto&t:g.d)t.value*=cpp_int(1)<<100;
 CycleRejectionFilter large_filter(large_source);if(!large_filter.may_be_cycle(cycle)||large_filter.may_be_cycle(wrong))throw runtime_error("large source sketch failed");
 rational_big_column_cache=true;
 auto budget=make_shared<VerificationCacheBudget>(128ull<<10);
 {ExactVerifier big(large_source,budget);if(!big.check(cycle)||big.check(wrong)||!big.check(cycle)||!big.big_checks||!big.expanded||!big.hits)throw runtime_error("cached big source coefficients failed");
  auto huge=cycle;for(auto&t:huge.d)t.value*=cpp_int(1)<<180;if(!big.check(huge))throw runtime_error("cached big candidate coefficients failed");
  if(!budget->used||budget->used>budget->limit)throw runtime_error("shared cache payload cap failed");
 }
 if(budget->used)throw runtime_error("shared cache payload reservation leaked");
 {auto columns=make_shared<ExactVerifier::ColumnCache>(large_source,budget);vector<unique_ptr<ExactVerifier>>pool;
  for(int i=0;i<6;i++)pool.push_back(make_unique<ExactVerifier>(large_source,budget,columns));
  parallel_for(pool.size(),6,[&](size_t i){for(int repeat=0;repeat<24;repeat++)if(!pool[i]->check(cycle)||pool[i]->check(wrong))throw runtime_error("shared exact columns raced");});
  uint64_t expanded=0,hits=0;for(auto&worker:pool){expanded+=worker->expanded;hits+=worker->hits;}
  if(expanded!=3||!hits)throw runtime_error("concurrent checks rebuilt identical columns");
 }
 if(budget->used)throw runtime_error("shared parallel cache reservation leaked");
 {auto tiny=make_shared<VerificationCacheBudget>(0);ExactVerifier no_room(large_source,tiny);if(!no_room.check(cycle)||no_room.check(wrong)||tiny->used||!no_room.fallbacks)throw runtime_error("bounded cache fallback failed");}
 rational_big_column_cache=false;
 interrupted=1;bool stopped=false;try{filter.may_be_cycle(cycle);}catch(const runtime_error&){stopped=true;}interrupted=0;if(!stopped)throw runtime_error("filter ignored interruption");
 for(auto&t:cycle.d)t.value*=cpp_int(1)<<100;if(!cached.check(cycle))throw runtime_error("GMP fallback rejected a large exact cycle");
 init_words(6);bool stale=false;try{filter.may_be_cycle(cycle);}catch(const runtime_error&){stale=true;}if(!stale)throw runtime_error("filter reused stale word tables");
 stale=false;try{cached.check(cycle);}catch(const runtime_error&){stale=true;}if(!stale)throw runtime_error("exact cache reused stale word tables");
 logline("PASS exact cached verification, GMP fallback, atomic CRT rejection, and "+to_string(tested)+" rejection-filter checks including intentional collisions",true);
 }catch(const exception&e){cerr<<e.what()<<"\n";return 1;}}
