#include "combined.hpp"
#include <regex>

int main(int argc,char**argv){try{
 filesystem::path output="combined-results",xlsx;bool use_xlsx=true;vector<filesystem::path>scans,files,ledgers;
 string family;int size=0;bool d_seen=false,m_seen=false,rebuild=false;
 for(int i=1;i<argc;i++){
  string flag=argv[i];auto value=[&](){if(i+1>=argc)throw runtime_error("missing value for "+flag);return string(argv[++i]);};
  if(flag=="--xlsx"||flag=="--workbook"){xlsx=value();use_xlsx=true;}else if(flag=="--no-xlsx")use_xlsx=false;else if(flag=="--combined-dir")output=value();else if(flag=="--ledger")ledgers.emplace_back(value());else if(flag=="--scan")scans.emplace_back(value());else if(flag=="--csv")files.emplace_back(value());
  else if(flag=="--group"||flag=="--instance")family=value();else if(flag=="--d"){size=combined::decimal(value(),1000000,"group size");d_seen=true;}
  else if(flag=="--m"){size=combined::decimal(value(),1000000,"group size");m_seen=true;}else if(flag=="--rebuild")rebuild=true;
  else if(flag=="--help"||flag=="-h"){
   cout<<"Merge existing Hurwitz CSV reports across k and coefficient fields. No homology is recomputed.\n"
       <<"  --scan ROOT                recursively import results_Sd_*/betti.csv and results_Dm_*/betti.csv\n"
       <<"  --ledger PATH              import a group_records.csv ledger with every coefficient field\n"
       <<"  --csv PATH --group symmetric --d D   import an explicitly identified report\n"
       <<"  --csv PATH --group dihedral --m M    import an explicitly identified report\n"
       <<"  --combined-dir PATH        shared output directory (default combined-results)\n"
       <<"  --rebuild                  regenerate whole/full CSVs and the workbook from record ledgers\n"
       <<"  --xlsx PATH               shared workbook path\n  --no-xlsx                 update CSVs only\n"
       <<"Repeat --scan or --csv for multiple inputs. Blank cells remain unknown.\n";return 0;
  }else throw runtime_error("unknown option "+flag);
 }
 signal(SIGINT,[](int){interrupted=1;});signal(SIGTERM,[](int){interrupted=1;});
 output=filesystem::absolute(output);workbook_output::configure(argv[0],output,xlsx,use_xlsx);
 if(scans.empty()&&files.empty()&&ledgers.empty()&&!rebuild)throw runtime_error("specify --scan ROOT, --csv PATH, or --rebuild; see --help");
 string explicit_group;
 if(!files.empty()){
  if(family.empty())family=m_seen?"dihedral":"symmetric";
  if(family!="symmetric"&&family!="dihedral"){if(d_seen||m_seen)throw runtime_error("use --instance without --d/--m");combined::validate_group(family);explicit_group=family;}
  else{if((d_seen&&m_seen)||(family=="symmetric"&&m_seen)||(family=="dihedral"&&d_seen)||size<2)throw runtime_error("identify --csv inputs using --instance NAME or symmetric/dihedral size flags");explicit_group=string(family=="symmetric"?"S":"D")+to_string(size);}
 }else if(!family.empty()||d_seen||m_seen)throw runtime_error("group flags apply to explicit --csv inputs; --scan infers each group from its result directory");
 map<string,vector<combined::Record>>incoming;
 auto import=[&](const string&group,const filesystem::path&path){
  auto records=combined::import_report(path);auto count=records.size();auto&destination=incoming[group];
  destination.insert(destination.end(),make_move_iterator(records.begin()),make_move_iterator(records.end()));
  logline("CSV_IMPORT group="+group+" records="+to_string(count)+" file="+path.string(),true);
 };
 auto import_ledger=[&](const filesystem::path&path){auto name=path.filename().string();string suffix="_records.csv";if(name.size()<=suffix.size()||name.compare(name.size()-suffix.size(),suffix.size(),suffix)!=0)throw runtime_error("ledger filename must be GROUP_records.csv");auto group=name.substr(0,name.size()-suffix.size());combined::validate_group(group);auto records=combined::read_ledger(path,group);for(auto&item:records)incoming[group].push_back(item.second);logline("CSV_IMPORT ledger="+path.string()+" records="+to_string(records.size()),true);};
 for(auto&path:ledgers)import_ledger(path);
 for(auto&path:files)import(explicit_group,path);
 regex report_name("^results_([A-Za-z][A-Za-z0-9_]*)_k[0-9]+_(Q|p[0-9]+)_(whole|full|both)$");
 size_t skipped=0;
 for(auto&root:scans){
  if(!filesystem::is_directory(root))throw runtime_error("scan root is not a directory: "+root.string());
  for(auto&entry:filesystem::recursive_directory_iterator(root)){
   if(!entry.is_regular_file())continue;
   if(regex_match(entry.path().filename().string(),regex("[A-Za-z][A-Za-z0-9_]*_records\\.csv"))){import_ledger(entry.path());continue;}
   if(entry.path().filename()!="betti.csv")continue;
   smatch match;auto parent=entry.path().parent_path().filename().string();
   if(!regex_match(parent,match,report_name)){skipped++;continue;}
   string group=match[1].str();combined::validate_group(group);import(group,entry.path());
  }
 }
 if(rebuild&&filesystem::is_directory(output))for(auto&entry:filesystem::directory_iterator(output)){
  auto name=entry.path().filename().string();string suffix="_records.csv";
  if(!entry.is_regular_file()||name.size()<=suffix.size()||name.compare(name.size()-suffix.size(),suffix.size(),suffix)!=0)continue;
  string group=name.substr(0,name.size()-suffix.size());combined::validate_group(group);incoming[group];
 }
 if(incoming.empty())throw runtime_error("no recognized reports or record ledgers found; legacy results_d* directories require explicit --csv group flags");
 for(auto&kv:incoming){auto result=combined::merge(output,kv.first,kv.second);logline("SAVED group="+kv.first+" added="+to_string(result.added)+" records="+to_string(result.total)+" whole_csv="+result.whole.string()+" full_csv="+result.full.string());}
 if(skipped)logline("CSV_SKIP unrecognized report directories="+to_string(skipped)+"; import legacy results_d* files explicitly with --csv and group flags",true);
 return 0;
 }catch(const exception&e){cerr<<"ERROR: "<<e.what()<<"\n";return interrupted?130:1;}}
