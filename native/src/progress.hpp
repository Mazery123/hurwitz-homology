#pragma once
#include "platform.hpp"
#include <condition_variable>

// Heartbeats run independently of the algebra. Counters are local phase
// counters, never estimates of the percentage of all remaining work.
struct WorkerProgress {
 mutex guard;
 bool active=false;
 int sector=-1;
 string phase="starting",step;
 uint64_t done=0,total=0,rank=0,entries=0;
 uint32_t prime=0;uint64_t prime_pass=0,precision_bits=0,certified=0,cycles=0,restarts=0;
 Clock::time_point started=Clock::now();
};
inline thread_local WorkerProgress* current_progress=nullptr;
inline bool progress_parallel_hook=[](){parallel_context_hooks.push_back([]{auto slot=current_progress;return [slot](const ParallelBody&body){auto previous=current_progress;current_progress=slot;try{body();}catch(...){current_progress=previous;throw;}current_progress=previous;};});return true;}();
inline void progress_phase(const string&phase,uint64_t total=0){
 if(!current_progress||progress_mode=="quiet")return;
 lock_guard<mutex>lock(current_progress->guard);auto&p=*current_progress;
 p.phase=phase;p.step.clear();p.done=0;p.total=total;p.rank=0;p.entries=0;p.started=Clock::now();
}
inline void progress_step(const string&step){if(!current_progress||progress_mode=="quiet")return;lock_guard<mutex>lock(current_progress->guard);current_progress->step=step;}
inline void progress_count(uint64_t done,uint64_t rank=0,uint64_t entries=0){
 if(!current_progress||progress_mode=="quiet")return;
 lock_guard<mutex>lock(current_progress->guard);
 current_progress->done=done;current_progress->rank=rank;current_progress->entries=entries;
}
inline void progress_rational(uint32_t prime,uint64_t pass,uint64_t bits,uint64_t certified,uint64_t cycles,uint64_t restarts){
 if(!current_progress||progress_mode=="quiet")return;lock_guard<mutex>lock(current_progress->guard);auto&p=*current_progress;
 p.prime=prime;p.prime_pass=pass;p.precision_bits=bits;p.certified=certified;p.cycles=cycles;p.restarts=restarts;
}
inline void progress_certified(uint64_t certified,uint64_t cycles){
 if(!current_progress||progress_mode=="quiet")return;lock_guard<mutex>lock(current_progress->guard);
 current_progress->certified=max(current_progress->certified,certified);current_progress->cycles=cycles;
}
inline string seconds_text(double value){ostringstream out;out<<fixed<<setprecision(1)<<value<<"s";return out.str();}
class ProgressHub {
 vector<unique_ptr<WorkerProgress>>slots;
 string component,stage="setup";
 int n,target;size_t required=0;
 atomic<size_t>saved{0};
 Clock::time_point weight_started;
 Clock::time_point cpu_sample_started=Clock::now();double cpu_sample=process_cpu_seconds();
 mutex guard;condition_variable wake;bool stopped=false;
 thread heartbeat;
 void emit(){
  vector<string>workers;
  for(size_t i=0;i<slots.size();i++){
   auto&p=*slots[i];lock_guard<mutex>lock(p.guard);if(!p.active)continue;
   ostringstream s;s<<"  worker="<<i+1<<" sector="<<p.sector<<" phase="<<p.phase;
   if(!p.step.empty())s<<" step="<<p.step;
   s<<" count="<<p.done;if(p.total)s<<"/"<<p.total;
   if(p.rank||p.entries)s<<" rank="<<p.rank<<" pivot_entries="<<p.entries;
   if(p.prime)s<<" prime="<<p.prime<<" pass="<<p.prime_pass<<" bits="<<p.precision_bits<<" certified="<<p.certified<<"/"<<p.cycles<<" restarts_this_run="<<p.restarts;
   s<<" phase_elapsed="<<seconds_text(elapsed(p.started));workers.push_back(s.str());
  }
  size_t total;string current;{lock_guard<mutex>lock(guard);total=required;current=stage;}
  auto sample_now=Clock::now();double sample_cpu=process_cpu_seconds();double cpu_percent=100*(sample_cpu-cpu_sample)/max(1e-9,chrono::duration<double>(sample_now-cpu_sample_started).count());cpu_sample=sample_cpu;cpu_sample_started=sample_now;
  ostringstream s;s<<"PROGRESS n="<<n<<"/"<<target<<" component="<<component
   <<" sectors_saved="<<saved.load()<<"/"<<(total?to_string(total):string("pending"))<<" sector_jobs="<<workers.size()
   <<" internal_compute_threads="<<internal_compute_threads.load()<<" thread_budget="<<thread_budget()<<" CPU="<<fixed<<setprecision(0)<<cpu_percent<<"%"
   <<" weight_elapsed="<<seconds_text(elapsed(weight_started))
   <<" RAM="<<fixed<<setprecision(1)<<budget_bytes()/1073741824.<<"/"<<memory_limit/1073741824.<<" GiB";
#ifdef __APPLE__
  auto memory=memory_accounting();s<<" RSS="<<memory.rss/1073741824.<<" GiB";if(memory.footprint_available)s<<" footprint="<<memory.footprint/1073741824.<<" GiB compressed="<<memory.compressed/1073741824.<<" GiB";
#endif
  if(workers.empty())s<<" phase="<<current;
  for(auto&line:workers)s<<"\n"<<line;
  logline(s.str(),true);
 }
public:
 ProgressHub(string label,int weight,int maximum,int workers,Clock::time_point start)
  :component(move(label)),n(weight),target(maximum),weight_started(start){
  for(int i=0;i<max(1,workers);i++)slots.push_back(make_unique<WorkerProgress>());
  if(progress_mode!="quiet")heartbeat=thread([this]{
   unique_lock<mutex>lock(guard);
   while(!wake.wait_for(lock,chrono::duration<double>(progress_interval),[this]{return stopped;})){
    lock.unlock();emit();lock.lock();
   }
  });
 }
 ~ProgressHub(){ {lock_guard<mutex>lock(guard);stopped=true;}wake.notify_all();if(heartbeat.joinable())heartbeat.join(); }
 void set_stage(const string&value){lock_guard<mutex>lock(guard);stage=value;}
 void set_total(size_t value){lock_guard<mutex>lock(guard);required=value;}
 WorkerProgress* acquire(int sector){
  for(auto&slot:slots){lock_guard<mutex>lock(slot->guard);if(slot->active)continue;
   slot->active=true;slot->sector=sector;slot->phase="starting";slot->step.clear();slot->done=slot->total=slot->rank=slot->entries=0;
   slot->prime=0;slot->prime_pass=slot->precision_bits=slot->certified=slot->cycles=slot->restarts=0;slot->started=Clock::now();return slot.get();}
  throw runtime_error("progress worker capacity exceeded");
 }
 void sector_saved(int sector,bool resumed=false){
  auto count=saved.fetch_add(1)+1;size_t total;{lock_guard<mutex>lock(guard);total=required;}
  bool milestone=total<=4||count==1||count==total||count%max<size_t>(1,(total+3)/4)==0;
  if(milestone||progress_mode=="verbose")logline(string(resumed?"RESUME":"CHECKPOINT")+" n="+to_string(n)+"/"+to_string(target)+" component="+component+" sector="+to_string(sector)+" sectors_saved="+to_string(count)+"/"+to_string(total),true);
 }
};
struct SectorActivity {
 WorkerProgress*previous=nullptr,*slot=nullptr;
 bool old_sector=parallel_sector_context;
 SectorActivity(ProgressHub&hub,int sector):previous(current_progress),slot(hub.acquire(sector)){current_progress=slot;parallel_sector_context=true;}
 ~SectorActivity(){parallel_sector_context=old_sector;current_progress=previous;lock_guard<mutex>lock(slot->guard);slot->active=false;}
};
