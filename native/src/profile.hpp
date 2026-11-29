#pragma once
#include <ctime>
namespace hur_profile {
enum Tag{matrix,elimination,quotient,dependencies,lift,normalize,transform,combination,initial_snapshot,initial_panel,initial_commit,tags};
inline const char*names[]={"matrix","elimination","quotient","dependencies","lift","normalize","transform","combination","initial_snapshot","initial_panel","initial_commit"};
struct Counter{atomic<uint64_t>calls{0},wall_ns{0},cpu_ns{0};};
inline array<Counter,tags>counters;
inline bool enabled(){static bool on=getenv("HUR_PROFILE")!=nullptr;return on;}
inline uint64_t thread_ns(){timespec t{};clock_gettime(CLOCK_THREAD_CPUTIME_ID,&t);return uint64_t(t.tv_sec)*1000000000+t.tv_nsec;}
struct Scope{
 Tag tag;Clock::time_point start;uint64_t cpu=0;bool on;
 explicit Scope(Tag t):tag(t),on(enabled()){if(on){start=Clock::now();cpu=thread_ns();}}
 ~Scope(){if(on){auto&c=counters[tag];c.calls++;c.wall_ns+=chrono::duration_cast<chrono::nanoseconds>(Clock::now()-start).count();c.cpu_ns+=thread_ns()-cpu;}}
};
inline void print(const string&label,bool reset=false){if(!enabled())return;for(int i=0;i<tags;i++){auto&c=counters[i];auto calls=reset?c.calls.exchange(0):c.calls.load();auto wall=reset?c.wall_ns.exchange(0):c.wall_ns.load();auto cpu=reset?c.cpu_ns.exchange(0):c.cpu_ns.load();if(calls)cout<<"PROFILE label="<<label<<" op="<<names[i]<<" calls="<<calls<<" wall_sum="<<wall/1e9<<" cpu_sum="<<cpu/1e9<<endl;}}
}
