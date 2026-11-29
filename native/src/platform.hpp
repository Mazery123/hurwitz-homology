#pragma once
#include <algorithm>
#include <atomic>
#include <chrono>
#include <csignal>
#include <cstdint>
#include <cstdlib>
#include <cstring>
#include <filesystem>
#include <fstream>
#include <functional>
#include <iomanip>
#include <iostream>
#include <limits>
#include <memory>
#include <map>
#include <mutex>
#include <numeric>
#include <queue>
#include <sstream>
#include <stdexcept>
#include <string>
#include <thread>
#include <condition_variable>
#include <deque>
#include <unordered_map>
#include <utility>
#include <vector>
#include <array>
#include <cassert>
#include <cmath>
#include <sys/resource.h>
#include <sys/file.h>
#include <fcntl.h>
#include <unistd.h>
#ifdef __APPLE__
#include <mach/mach.h>
#endif
#include "bigint.hpp"
using namespace std;
using Clock=chrono::steady_clock;
inline mutex output_mutex;
inline mutex allocation_mutex;
inline volatile sig_atomic_t interrupted=0;
inline atomic<bool> cancelled{false};
inline int worker_threads=6;
inline int reconstruction_primes=32;
// Rational-only tuning; these settings do not enter checkpoint identities.
inline bool rational_rejection_filter=true;
inline bool rational_big_column_cache=false;
inline bool rational_reuse_verifier_cache=true;
inline int rational_check_workers=0;
inline uint64_t rational_verifier_cache=512ull<<20;
// Zero means that the memory budget, rather than an arbitrary entry count, is
// the storage guard. An explicit --pivot-limit remains available.
inline uint64_t memory_limit=12ull<<30,word_cache_limit=128ull<<20,pivot_entry_limit=0;
inline double progress_interval=10;
inline string progress_mode="compact";
inline unique_ptr<ofstream> diagnostic_log;
inline Clock::time_point program_started=Clock::now();
inline double elapsed(Clock::time_point t){return chrono::duration<double>(Clock::now()-t).count();}
#include "profile.hpp"
inline uint64_t peak_bytes(){rusage u{};getrusage(RUSAGE_SELF,&u);
#ifdef __APPLE__
 return u.ru_maxrss;
#else
 return uint64_t(u.ru_maxrss)*1024;
#endif
}
inline uint64_t resident_bytes(){
#ifdef __APPLE__
 mach_task_basic_info_data_t info{};mach_msg_type_number_t count=MACH_TASK_BASIC_INFO_COUNT;
 if(task_info(mach_task_self(),MACH_TASK_BASIC_INFO,reinterpret_cast<task_info_t>(&info),&count)==KERN_SUCCESS)return info.resident_size;
#elif defined(__linux__)
 static const uint64_t page_size=uint64_t(sysconf(_SC_PAGESIZE));
 int fd=open("/proc/self/statm",O_RDONLY);
 if(fd>=0){
  char buf[128];ssize_t n=read(fd,buf,sizeof(buf)-1);close(fd);
  if(n>0){buf[n]='\0';char*p=buf;strtoull(p,&p,10);uint64_t resident=strtoull(p,nullptr,10);return resident*page_size;}
 }
#endif
 return peak_bytes();
}
struct MemoryAccounting {uint64_t rss=0,footprint=0,compressed=0;bool footprint_available=false;};
inline MemoryAccounting memory_accounting(){
 MemoryAccounting out;out.rss=resident_bytes();
#ifdef __APPLE__
 task_vm_info_data_t info{};mach_msg_type_number_t count=TASK_VM_INFO_COUNT;
 if(task_info(mach_task_self(),TASK_VM_INFO,reinterpret_cast<task_info_t>(&info),&count)==KERN_SUCCESS&&count>=TASK_VM_INFO_REV1_COUNT){out.footprint=info.phys_footprint;out.compressed=info.compressed;out.footprint_available=true;}
#endif
 return out;
}
inline uint64_t budget_bytes(){auto m=memory_accounting();return max(m.rss,m.footprint);}
inline uint64_t rss_kib(){return peak_bytes()/1024;}
inline double process_cpu_seconds(){rusage r{};getrusage(RUSAGE_SELF,&r);return r.ru_utime.tv_sec+r.ru_utime.tv_usec/1e6+r.ru_stime.tv_sec+r.ru_stime.tv_usec/1e6;}
inline void logline(const string&s,bool important=false){
 auto starts=[&](const char*p){return s.rfind(p,0)==0;};
 bool result=starts("RESULT")||starts("SAVED")||starts("STOP")||starts("All reported")||starts("Positive counts");
 bool show=progress_mode=="verbose"||(progress_mode=="compact"&&(important||result||starts("RUN")||starts("N_BEGIN")||starts("START")||starts("SYMMETRY")))||(progress_mode=="quiet"&&result);
 if(!show&&!diagnostic_log)return;
 lock_guard<mutex>lock(output_mutex);ostringstream line;line<<fixed<<setprecision(1)<<"["<<elapsed(program_started)<<"s; "<<resident_bytes()/1048576.<<" MiB] "<<s;
 if(show)cout<<line.str()<<endl;if(diagnostic_log)*diagnostic_log<<line.str()<<endl;
}
inline void open_diagnostic_log(const filesystem::path&path){
 if(path.empty())return;if(!path.parent_path().empty())filesystem::create_directories(path.parent_path());
 diagnostic_log=make_unique<ofstream>(path,ios::app);if(!*diagnostic_log)throw runtime_error("cannot open --log-file "+path.string());
}
inline uint64_t sampled_budget_bytes(uint64_t additional=0){
 static atomic<int64_t>last_ns{0};static atomic<uint64_t>cached{0};
 auto now=chrono::duration_cast<chrono::nanoseconds>(Clock::now().time_since_epoch()).count();
 auto prev=last_ns.load(memory_order_relaxed);
 auto cur=cached.load(memory_order_relaxed);
 if(cur&&additional<(1ull<<20)&&now-prev<20000000&&cur<=memory_limit&&additional<=memory_limit-cur)return cur;
 cur=budget_bytes();cached.store(cur,memory_order_relaxed);last_ns.store(now,memory_order_relaxed);return cur;
}
inline void check_resources(uint64_t additional=0){
 if(interrupted)throw runtime_error("interrupted; completed checkpoints and sectors are retained");
 if(cancelled.load(memory_order_relaxed))throw runtime_error("another worker stopped; resume with the same command");
 auto current=sampled_budget_bytes(additional);if(current>memory_limit||additional>memory_limit-current)throw runtime_error("memory budget reached (max of RSS and macOS footprint when available); resume with fewer threads, a narrower strip, or a larger --memory-gb");
}
inline void check_pivot_limit(uint64_t entries){
 if(pivot_entry_limit&&entries>pivot_entry_limit)throw runtime_error("pivot storage limit reached: entries="+to_string(entries)+" limit="+to_string(pivot_entry_limit)+"; raise --pivot-limit or use --pivot-limit auto (the --memory-gb guard remains active); resume with the same checkpoint directory");
}
// All nested jobs share one persistent fork/join pool. A waiting caller helps
// its children, so an idle sector's core can join the remaining sector.
inline int thread_budget(){int n=max(1,worker_threads);if(auto s=getenv("HUR_THREAD_BUDGET"))n=min(n,max(1,atoi(s)));return n;}
inline int internal_workers(){int n=thread_budget();if(auto s=getenv("HUR_CERT_WORKERS"))n=min(n,max(1,atoi(s)));return n;}
using ParallelBody=function<void()>;
using ParallelContext=function<void(const ParallelBody&)>;
inline vector<function<ParallelContext()>>parallel_context_hooks;
inline thread_local bool parallel_sector_context=false;
inline thread_local int parallel_internal_depth=0;
inline atomic<int>internal_compute_threads{0};
class SharedComputePool {
 mutex guard;condition_variable wake;deque<ParallelBody>jobs;vector<thread>workers;bool stop=false;
public:
 explicit SharedComputePool(int n){for(int i=1;i<n;i++)workers.emplace_back([this]{for(;;){ParallelBody job;{unique_lock<mutex>l(guard);wake.wait(l,[&]{return stop||!jobs.empty();});if(stop&&jobs.empty())return;job=move(jobs.front());jobs.pop_front();}job();}});}
 ~SharedComputePool(){{lock_guard<mutex>l(guard);stop=true;}wake.notify_all();for(auto&t:workers)t.join();}
 void submit(ParallelBody job){{lock_guard<mutex>l(guard);jobs.push_front(move(job));}wake.notify_one();}
 bool help(){ParallelBody job;{lock_guard<mutex>l(guard);if(jobs.empty())return false;job=move(jobs.front());jobs.pop_front();}job();return true;}
 void wait(atomic<int>&left){while(left.load(memory_order_acquire)){if(!help()){unique_lock<mutex>l(guard);wake.wait_for(l,chrono::milliseconds(1),[&]{return !jobs.empty()||!left.load(memory_order_acquire);});}}}
 void completed(){{lock_guard<mutex>l(guard);}wake.notify_all();}
};
inline SharedComputePool&compute_pool(){static SharedComputePool pool(thread_budget());return pool;}
template<class Function>void parallel_for(size_t count,int threads,Function function){
 if(!count)return;int lanes=max(1,min<int>(min(threads,thread_budget()),count));
 if(lanes==1){for(size_t i=0;i<count;i++){if((i&1023)==0)check_resources();function(i);}return;}
 auto&pool=compute_pool();vector<ParallelContext>contexts;for(auto&hook:parallel_context_hooks)contexts.push_back(hook());
 bool internal=parallel_sector_context;atomic<size_t>next{0};atomic<int>left{lanes};exception_ptr failure;mutex failure_mutex;
 ParallelBody work=[&]{try{size_t iter=0;for(;;){auto i=next.fetch_add(1,memory_order_relaxed);if(i>=count||cancelled.load(memory_order_relaxed))break;if((iter++&255)==0)check_resources();function(i);}}catch(...){lock_guard<mutex>l(failure_mutex);if(!failure)failure=current_exception();cancelled=true;}};
 ParallelBody contextual=work;for(auto&context:contexts){auto body=move(contextual);contextual=[context,body]{context(body);};}
 auto runner=[&]{bool old=parallel_sector_context;parallel_sector_context=internal;bool counted=internal&&parallel_internal_depth++==0;if(counted)internal_compute_threads++;
  try{contextual();}catch(...){lock_guard<mutex>l(failure_mutex);if(!failure)failure=current_exception();cancelled=true;}
  if(internal){--parallel_internal_depth;if(counted)internal_compute_threads--;}parallel_sector_context=old;if(left.fetch_sub(1,memory_order_acq_rel)==1)pool.completed();};
 for(int i=1;i<lanes;i++)pool.submit(runner);runner();pool.wait(left);if(failure)rethrow_exception(failure);
}
struct WideKey{uint64_t a,b;bool operator==(const WideKey&o)const{return a==o.a&&b==o.b;}};
struct WideHash{size_t operator()(const WideKey&k)const{auto x=k.a^(k.b+0x9e3779b97f4a7c15ull+(k.a<<6)+(k.a>>2));x^=x>>30;x*=0xbf58476d1ce4e5b9ull;x^=x>>27;x*=0x94d049bb133111ebull;return x^(x>>31);}};
struct RunLock{int fd=-1;explicit RunLock(const filesystem::path&path){filesystem::create_directories(path.parent_path());fd=open(path.c_str(),O_CREAT|O_RDWR,0600);if(fd<0||flock(fd,LOCK_EX|LOCK_NB))throw runtime_error("checkpoint directory is already in use, or cannot be locked");}~RunLock(){if(fd>=0){flock(fd,LOCK_UN);close(fd);}}};
