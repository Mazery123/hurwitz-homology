#pragma once
#include "platform.hpp"
#include "workbook.hpp"
#include <cerrno>
#include <optional>
#include <set>
#include <tuple>

// A group-wide record ledger is authoritative. The wide CSV is a derived view.
// Different k cutoffs and coefficient executables share this exact merge code.
namespace combined {
inline bool prime_number(uint32_t p){
 static thread_local map<uint32_t,bool>cache;
 auto known=cache.find(p);if(known!=cache.end())return known->second;
 auto test=[&](){
 if(p<2)return false;if(p%2==0)return p==2;
 for(uint32_t q=3;uint64_t(q)*q<=p;q+=2)if(p%q==0)return false;
 return true;};
 bool result=test();cache.emplace(p,result);return result;
}
inline uint64_t decimal(const string&s,uint64_t limit,const string&label){
 if(s.empty())throw runtime_error("empty "+label+" in combined CSV input");
 uint64_t out=0;
 for(char c:s){if(c<'0'||c>'9'||uint64_t(c-'0')>limit||out>(limit-uint64_t(c-'0'))/10)throw runtime_error("invalid "+label+" in combined CSV input: "+s);out=out*10+unsigned(c-'0');}
 return out;
}
inline cpp_int dimension(const string&s){
 if(s.empty()||s.size()>1048576||!all_of(s.begin(),s.end(),[](char c){return c>='0'&&c<='9';}))throw runtime_error("invalid nonnegative Betti number in combined CSV input");
 cpp_int value;value.set_string(s);return value;
}
inline uint32_t field_prime(const string&field){
 if(field=="Q")return 0;
 if(field.size()<2||field[0]!='p')throw runtime_error("unsupported coefficient field in CSV: "+field);
 auto p=decimal(field.substr(1),2147483647,"prime");
 if(!prime_number(p))throw runtime_error("CSV coefficient field is not prime: "+field);
 return uint32_t(p);
}
inline string field_name(uint32_t p){return p?"p"+to_string(p):"Q";}
inline void validate_group(const string&group){
 auto letter=[](char c){return (c>='A'&&c<='Z')||(c>='a'&&c<='z');};
 if(group.empty()||group.size()>25||!letter(group[0])||!all_of(group.begin(),group.end(),[&](char c){return letter(c)||(c>='0'&&c<='9')||c=='_';}))throw runtime_error("invalid combined instance name: "+group);
}

// RFC-style quoted CSV, including CRLF and quoted source paths with newlines.
class CsvReader {
 ifstream in;bool first=true;
public:
 explicit CsvReader(const filesystem::path&path):in(path,ios::binary){if(!in)throw runtime_error("cannot read CSV "+path.string());}
 bool row(vector<string>&out){
  out.clear();string cell;bool quoted=false,closed=false,any=false;
  for(;;){int ch=in.get();
   if(ch==EOF){if(in.bad())throw runtime_error("CSV read failed");if(quoted)throw runtime_error("unterminated quoted CSV field");if(!any)return false;out.push_back(move(cell));break;}
   any=true;char c=char(ch);
   if(quoted){if(c=='"'){if(in.peek()=='"'){in.get();cell+='"';}else{quoted=false;closed=true;}}else cell+=c;}
   else if(c==','){out.push_back(move(cell));cell.clear();closed=false;}
   else if(c=='\n'||c=='\r'){if(c=='\r'&&in.peek()=='\n')in.get();out.push_back(move(cell));break;}
   else if(c=='"'&&cell.empty()&&!closed)quoted=true;
   else{if(closed||c=='"')throw runtime_error("invalid quoting in CSV field");cell+=c;}
   if(cell.size()>1048576)throw runtime_error("CSV field exceeds safety limit");
  }
  if(first){first=false;if(!out.empty()&&out[0].rfind("\xEF\xBB\xBF",0)==0)out[0].erase(0,3);}
  return true;
 }
};
inline void csv_cell(ostream&out,const string&s){
 if(s.find_first_of(",\"\r\n")==string::npos){out<<s;return;}
 out<<'"';for(char c:s){if(c=='"')out<<'"';out<<c;}out<<'"';
}
inline void csv_row(ostream&out,const vector<string>&row){
 for(size_t i=0;i<row.size();i++){if(i)out<<',';csv_cell(out,row[i]);}out<<'\n';
}

struct Record {
 int n=0,degree=0,space=0; // space: 0 whole cover, 1 full monodromy
 uint32_t prime=0; // zero means a certified rational computation
 cpp_int value;
 int kmax=0;
 string source;
};
using Key=tuple<int,int,int,uint32_t>;
inline Key key(const Record&r){return {r.n,r.degree,r.space,r.prime};}
inline string coordinate(const string&group,const Record&r){return group+" n="+to_string(r.n)+" b"+to_string(r.degree)+" "+(r.space?"full":"whole")+" "+field_name(r.prime);}
inline void validate(const Record&r){
 if(r.n<1||r.degree<0||r.degree>30||r.kmax<r.degree||r.kmax>30||r.space<0||r.space>1||r.value<0||(r.prime&&!prime_number(r.prime)))throw runtime_error("invalid combined CSV record");
}

class GroupLock {
 int fd=-1;
public:
 explicit GroupLock(const filesystem::path&path){
  fd=open(path.c_str(),O_CREAT|O_RDWR,0600);if(fd<0)throw runtime_error("cannot open combined CSV lock "+path.string());
  bool announced=false;
  for(;;){if(flock(fd,LOCK_EX|LOCK_NB)==0)break;
   int error=errno;
   if((error!=EWOULDBLOCK&&error!=EAGAIN&&error!=EINTR)||interrupted){close(fd);fd=-1;throw runtime_error(interrupted?"interrupted while waiting for combined CSV":"cannot lock combined CSV");}
   if(!announced){logline("CSV_WAIT another run is updating "+path.parent_path().string(),true);announced=true;}
   this_thread::sleep_for(chrono::milliseconds(50));
  }
 }
 ~GroupLock(){if(fd>=0){flock(fd,LOCK_UN);close(fd);}}
 GroupLock(const GroupLock&)=delete;
 GroupLock&operator=(const GroupLock&)=delete;
};

inline const vector<string>&ledger_header(){
 static const vector<string>h{"group","n","degree","space","coefficient_field","value","source_kmax","source_csv"};return h;
}
inline map<Key,Record>read_ledger(const filesystem::path&path,const string&group){
 map<Key,Record>records;if(!filesystem::exists(path))return records;
 CsvReader reader(path);vector<string>row;
 if(!reader.row(row)||row!=ledger_header())throw runtime_error("unrecognized combined record ledger "+path.string());
 while(reader.row(row)){
  if(row.size()!=8||row[0]!=group)throw runtime_error("wrong group or column count in combined record ledger");
  Record r;r.n=decimal(row[1],INT32_MAX,"n");r.degree=decimal(row[2],30,"degree");
  if(row[3]!="whole"&&row[3]!="full")throw runtime_error("invalid locus in combined record ledger");r.space=row[3]=="full";
  r.prime=field_prime(row[4]);r.value=dimension(row[5]);r.kmax=decimal(row[6],30,"kmax");r.source=row[7];validate(r);
  if(!records.emplace(key(r),move(r)).second)throw runtime_error("duplicate coordinate in combined record ledger");
  if((records.size()&4095)==0)check_resources();
 }
 return records;
}
inline void write_ledger(const filesystem::path&path,const string&group,const map<Key,Record>&records){
 ofstream out(path,ios::binary|ios::trunc);if(!out)throw runtime_error("cannot write combined CSV "+path.string());csv_row(out,ledger_header());
 for(auto&kv:records){auto&r=kv.second;csv_row(out,{group,to_string(r.n),to_string(r.degree),r.space?"full":"whole",field_name(r.prime),r.value.str(),to_string(r.kmax),r.source});}
 out.close();if(!out)throw runtime_error("combined CSV ledger write failed");
}
struct Cell {optional<cpp_int> rational,upper;vector<uint32_t>primes;};
using CellKey=tuple<int,int,int>;
inline map<CellKey,Cell>summarize(const string&group,const map<Key,Record>&records){
 map<CellKey,Cell>cells;
 for(auto&kv:records){auto&r=kv.second;auto&c=cells[{r.n,r.degree,r.space}];
  if(!r.prime)c.rational=r.value;
  else if(!c.upper||r.value<*c.upper){c.upper=r.value;c.primes={r.prime};}
  else if(r.value==*c.upper)c.primes.push_back(r.prime);
 }
 for(auto&kv:cells){auto&c=kv.second;if(c.rational&&c.upper&&*c.rational>*c.upper){auto [n,h,s]=kv.first;throw runtime_error("rational value exceeds finite-field bound for "+group+" n="+to_string(n)+" b"+to_string(h)+(s?" full":" whole"));}}
 return cells;
}
// A cell is either a known rational number or one best field bound.
// Agreement at primes alone never produces a positive exact value.
inline string display_value(const Cell&cell){
 if(cell.rational)return cell.rational->str();
 if(!cell.upper)return "";
 if(*cell.upper==0)return "0"; // A field upper bound of zero certifies rational zero.
 if(cell.primes.empty())throw runtime_error("missing prime for combined CSV bound");
 auto witness=*min_element(cell.primes.begin(),cell.primes.end());
 return "<="+cell.upper->str()+" ("+to_string(witness)+")";
}
inline void write_view(const filesystem::path&path,const map<CellKey,Cell>&cells,int space){
 set<int>weights;int highest=0;
 // Match axes across the whole/full files, leaving unavailable cells blank.
 for(auto&kv:cells){weights.insert(get<0>(kv.first));highest=max(highest,get<1>(kv.first));}
 ofstream out(path,ios::binary|ios::trunc);if(!out)throw runtime_error("cannot write combined CSV "+path.string());
 vector<string>header{"n"};for(int h=0;h<=highest;h++)header.push_back("b"+to_string(h));csv_row(out,header);
 for(auto n:weights){vector<string>row{to_string(n)};
  for(int h=0;h<=highest;h++){
   auto it=cells.find({n,h,space});row.push_back(it==cells.end()?string(""):display_value(it->second));
  }csv_row(out,row);
 }
 out.close();if(!out)throw runtime_error("combined CSV view write failed");
}
struct Update {filesystem::path whole,full,ledger;size_t added=0,total=0;};
inline Update merge(const filesystem::path&directory,const string&group,const vector<Record>&incoming){
 validate_group(group);filesystem::create_directories(directory);GroupLock lock(directory/("."+group+".lock"));
 Update result{directory/(group+"_whole.csv"),directory/(group+"_full.csv"),directory/(group+"_records.csv")};
 auto records=read_ledger(result.ledger,group);
 for(auto&r:incoming){validate(r);auto [it,inserted]=records.emplace(key(r),r);
  if(inserted){result.added++;continue;}
  if(it->second.value!=r.value)throw runtime_error("conflicting Betti values for "+coordinate(group,r)+"; existing combined CSV is unchanged");
  if(r.kmax>it->second.kmax||(r.kmax==it->second.kmax&&r.source<it->second.source)){it->second.kmax=r.kmax;it->second.source=r.source;}
 }
 auto cells=summarize(group,records);result.total=records.size();
 auto ledger_tmp=filesystem::path(result.ledger.string()+".tmp");
 auto whole_tmp=filesystem::path(result.whole.string()+".tmp"),full_tmp=filesystem::path(result.full.string()+".tmp");
 // Prepare every file before committing any. If interrupted between renames,
 // the ledger remains authoritative and the next update repairs both views.
 write_ledger(ledger_tmp,group,records);write_view(whole_tmp,cells,0);write_view(full_tmp,cells,1);
 filesystem::rename(ledger_tmp,result.ledger);filesystem::rename(whole_tmp,result.whole);filesystem::rename(full_tmp,result.full);
 workbook_output::update(directory,group);
 return result;
}

// Import the solver's existing per-run reports without recomputing homology.
inline vector<Record>import_report(const filesystem::path&path){
 CsvReader reader(path);vector<string>header,row;if(!reader.row(header))throw runtime_error("empty result CSV "+path.string());
 map<string,size_t>columns;for(size_t i=0;i<header.size();i++)if(!columns.emplace(header[i],i).second)throw runtime_error("duplicate result CSV column");
 for(string required:{"n","coefficient_field","rational_status"})if(!columns.count(required))throw runtime_error("missing result CSV column "+required+" in "+path.string());
 struct DegreeColumn {size_t col;int h,space;};vector<DegreeColumn>degrees;int kmax=-1;
 for(size_t col=0;col<header.size();col++)for(int s=0;s<2;s++){
  string prefix=s?"full_b":"whole_b";if(header[col].rfind(prefix,0)!=0)continue;
  int h=decimal(header[col].substr(prefix.size()),30,"degree");degrees.push_back({col,h,s});kmax=max(kmax,h);
 }
 if(degrees.empty())throw runtime_error("no Betti columns in "+path.string());
 vector<Record>records;string source=filesystem::absolute(path).string();
 while(reader.row(row)){
  if(row.size()!=header.size())throw runtime_error("wrong result CSV row width in "+path.string());
  int n=decimal(row[columns.at("n")],INT32_MAX,"n");auto p=field_prime(row[columns.at("coefficient_field")]);
  string expected=p?"finite_field_upper_bounds":"rationally_certified";
  if(row[columns.at("rational_status")]!=expected)throw runtime_error("uncertified or mismatched coefficient status in "+path.string());
  for(auto c:degrees){if(row[c.col].empty())continue;Record r{n,c.h,c.space,p,dimension(row[c.col]),kmax,source};validate(r);records.push_back(move(r));}
 }
 return records;
}
} // namespace combined
