#pragma once
#include "platform.hpp"
#include <spawn.h>
#include <sys/wait.h>
#include <cerrno>
extern char **environ;

// Reporting configuration is independent of all mathematical checkpoint keys.
namespace workbook_output {
inline bool enabled=false;
inline filesystem::path destination,helper;
inline filesystem::path executable_path(const string&arg){
 if(arg.find('/')!=string::npos)return filesystem::absolute(arg);
 if(auto path=getenv("PATH")){istringstream in(path);string part;while(getline(in,part,':')){auto p=filesystem::path(part.empty()?".":part)/arg;if(filesystem::exists(p))return filesystem::absolute(p);}}
 return filesystem::absolute(arg);
}
inline void configure(const string&executable,const filesystem::path&combined,const filesystem::path&requested,bool active){
 enabled=active;destination=filesystem::absolute(requested.empty()?combined/"Hurwitz_homology.xlsx":requested);
 auto binary=executable_path(executable);helper=binary.parent_path().parent_path()/"tools"/"update_workbook.py";
 if(!filesystem::exists(helper))helper=filesystem::current_path()/"tools"/"update_workbook.py";
 if(enabled&&!filesystem::is_regular_file(helper))throw runtime_error("workbook updater not found; keep tools/update_workbook.py beside the project, or use --no-xlsx");
}
inline void update(const filesystem::path&combined,const string&group){
 if(!enabled)return;
 vector<string>args{"python3",helper.string(),"--combined-dir",filesystem::absolute(combined).string(),"--xlsx",destination.string(),"--group",group};
 if(progress_mode=="quiet")args.push_back("--quiet");
 vector<char*>argv;for(auto&s:args)argv.push_back(s.data());argv.push_back(nullptr);
 logline("XLSX updating group="+group+" workbook="+destination.string(),true);
 pid_t child;int error=posix_spawnp(&child,"python3",nullptr,nullptr,argv.data(),environ);
 if(error)throw runtime_error("cannot start Python 3 workbook updater ("+to_string(error)+"); CSV records are saved; install Python 3 or use --no-xlsx");
 int status=0;while(waitpid(child,&status,0)<0){if(errno==EINTR)continue;throw runtime_error("cannot wait for workbook updater; CSV records are saved");}
 if(!WIFEXITED(status)||WEXITSTATUS(status)!=0)throw runtime_error("workbook update failed; committed CSV records and checkpoints are retained");
}
}
