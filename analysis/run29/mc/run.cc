#include "campaign.h"
#include "manifest.h"
#include "../include/lfjet_hash.h"
#include <algorithm>
#include <chrono>
#include <iostream>
#include <set>

namespace lfmc
{
Samples read_samples(const string &text)
{
  const auto plan = planned_segments();
  Samples result;
  std::istringstream lines(text);
  std::vector<std::pair<double,double>> windows;
  string line;
  while (std::getline(lines,line))
  {
    std::istringstream in(line);
    string name,sigma,lo,hi,cap,use,extra;
    if (!(in>>name) || name[0]=='#') continue;
    if (!(in>>sigma>>lo>>hi>>cap>>use) || in>>extra || !plan.count(name) || result.count(name) ||
        (use!="0" && use!="1")) throw std::runtime_error("Invalid sample: "+line);
    const Sample s{as_double(sigma),as_double(lo),as_double(hi),cap=="-" ? -1 : as_double(cap),use=="1"};
    if (!(s.sigma>0 && std::isfinite(s.sigma) && s.lo>=0 && s.hi>s.lo &&
          (cap=="-" || (s.raw_cap>0 && std::isfinite(s.raw_cap)))))
      throw std::runtime_error("Invalid cross section or window: "+line);
    result.emplace(name,s);
    if (s.nominal) windows.emplace_back(s.lo,s.hi);
  }
  std::sort(windows.begin(),windows.end());
  if (windows.empty() || result.size()!=plan.size()) throw std::runtime_error("Incomplete sample configuration");
  double next = 0;
  for (auto [lo,hi] : windows)
  {
    if (lo!=next) throw std::runtime_error("Gap or overlap in truth jet windows");
    next = hi;
  }
  return result;
}

long long count_of(const Counts &counts, const string &key)
{
  const auto pos = counts.find(key);
  return pos==counts.end() ? 0 : pos->second;
}

namespace
{
string contents(const fs::path &path)
{
  std::ifstream in(path,std::ios::binary);
  if (!in) throw std::runtime_error("Cannot open "+path.string());
  std::ostringstream data;
  data << in.rdbuf();
  if (in.bad() || data.str().empty()) throw std::runtime_error("Empty or unreadable "+path.string());
  return data.str();
}

struct Segment
{
  int id, events;
  string path;
};
using Chunks = std::map<std::pair<string,int>,std::vector<Segment>>;

Chunks make_plan(const string &text,int chunk, std::map<Exposure,long long> &totals)
{
  const auto plan=planned_segments();
  std::istringstream in(text);
  Chunks parts;
  std::set<std::pair<string,int>> seen;
  string line,version;
  while (std::getline(in,line))
  {
    const auto col=split_fields(line,'\t');
    if (col.size()!=5) throw std::runtime_error("Malformed segment row: "+line);
    const auto &name=col[0];
    const int id=as_int(col[1]), events=as_int(col[2]);
    const fs::path path=col[3];
    if (!plan.count(name) || id<0 || id>=plan.at(name) || !seen.emplace(name,id).second || !path.is_absolute())
      throw std::runtime_error("Duplicate or invalid segment "+name+"/"+col[1]);
    if (version.empty()) version=col[4];
    if (col[4]!=version) throw std::runtime_error("Different production versions in manifest");
    if (version=="pilot")
    {
      if (name!="MB" || id!=0 || events!=100) throw std::runtime_error("Invalid pilot");
    }
    else if (version!=expected_code || events!=1000 || path.parent_path().filename()!=name ||
             path.filename()!=std::to_string(1000000+id).substr(1))
      throw std::runtime_error("Production identity mismatch: "+line);
    totals[{name,id%2 ? "test" : "train"}]+=events;
    parts[{name,id/chunk}].push_back({id,events,col[3]});
  }
  if (parts.empty()) throw std::runtime_error("No input segments");
  return parts;
}

void scan_chunk(const fs::path &path, const string &sample, const std::vector<Segment> &rows, const Cuts &cuts)
{
  std::map<string,Counts> counts;
  for (const auto &s : rows)
  {
    try
    {
      const auto batch=read_segment(s.path,s.id,s.events);
      auto &n=counts[s.id%2 ? "test" : "train"];
      if (int(batch.size())!=s.events) throw std::runtime_error("Event count mismatch");
      for (const auto &item : batch) analyze(n,item.second,cuts);
    }
    catch (const std::exception &e) { throw std::runtime_error(s.path+": "+e.what()); }
  }
  const auto draft=path.string()+".tmp."+std::to_string(getpid());
  try
  {
    std::ofstream out;
    out.exceptions(std::ios::failbit|std::ios::badbit);
    out.open(draft);
    for (const auto &[fold,values] : counts)
      for (const auto &[k,v] : values) out << sample << ',' << fold << ',' << k << ',' << v << '\n';
    out.close();
    fs::rename(draft,path);
  }
  catch (...) { std::error_code ec; fs::remove(draft,ec); throw; }
}

void merge_chunk(const fs::path &path,const string &sample,Raw &raw)
{
  std::ifstream in(path);
  string line;
  while (std::getline(in,line))
  {
    const auto i=line.find(','), j=line.find(',',i+1), end=line.rfind(',');
    const auto fold=line.substr(i+1,j-i-1);
    if (line.substr(0,i)!=sample || j>=end || (fold!="train" && fold!="test") ||
        string("BMDQLE").find(line.at(j+1))==string::npos)
      throw std::runtime_error("Corrupt cache "+path.string());
    const auto key=line.substr(j+1,end-j-1);
    std::size_t pos;
    const auto n=std::stoll(line.substr(end+1),&pos);
    if (n<0 || pos!=line.size()-end-1) throw std::runtime_error("Corrupt counter in "+path.string());
    raw[{sample,fold}][key]+=n;
  }
  if (!in.eof()) throw std::runtime_error("Failed to read "+path.string());
}

string json_string(const string &s)
{
  std::ostringstream out;
  out << '"';
  for (unsigned char c : s)
  {
    if (c=='"' || c=='\\') out << '\\' << c;
    else if (c<32) out << "\\u" << std::hex << std::setfill('0') << std::setw(4) << int(c);
    else out << c;
  }
  return out.str()+'"';
}
}

string read_text(const fs::path &path) { return contents(path); }

void run(const ScanOptions &o)
{
  if (o.manifest.empty() || o.work.empty() || o.chunk<1 || o.chunk>500 || o.shards<1 ||
      o.shard < -1 || o.shard>=o.shards || (o.shard>=0 && o.merge_only) ||
      !(o.weight>=0 && std::isfinite(o.weight) && o.daughter_pt>=0 && std::isfinite(o.daughter_pt)))
    throw std::runtime_error("Invalid scan options");
  const auto text=contents(o.manifest), config_text=contents(o.config);
  const auto samples=read_samples(config_text);
  const auto binary=sha256(contents(o.executable));
  std::map<Exposure,long long> totals;
  auto chunks=make_plan(text,o.chunk,totals);
  const auto cache=o.work/"cache";
  fs::create_directories(cache);
  Raw raw;
  int index=0;
  std::size_t segments=0;
  for (auto &[key,rows] : chunks)
  {
    if (o.shard>=0 && (index++ % o.shards)!=o.shard) continue;
    const auto &[sample,id]=key;
    const auto &s=samples.at(sample);
    std::sort(rows.begin(),rows.end(),[](const auto &a,const auto &b){return a.id<b.id;});
    segments+=rows.size();
    std::ostringstream identity;
    identity << binary << '\n' << config_text << '\n' << number(o.weight) << '\t' << number(o.daughter_pt) << '\n';
    for (const auto &r : rows) identity << r.id << '\t' << r.events << '\t' << r.path << '\n';
    const auto path=cache/(sample+"-"+std::to_string(id)+"-"+sha256(identity.str())+".csv");
    if (!fs::exists(path))
    {
      if (o.merge_only) throw std::runtime_error("Missing cache "+path.string());
      std::cout << "Scanning " << sample << " block " << id << " (" << rows.size() << " segments)" << std::endl;
      scan_chunk(path,sample,rows,{s.lo,s.hi,s.raw_cap,o.weight,o.daughter_pt});
    }
    if (o.shard<0) merge_chunk(path,sample,raw);
  }
  if (o.shard>=0) return;
  publish_counts(o,raw,totals,segments,config_text,text,false,false);
}

void publish_counts(const ScanOptions &o,Raw &raw,const std::map<Exposure,long long> &totals,
                    std::size_t segments,const string &config_text,const string &text,bool matched,bool partial)
{
  const auto samples=read_samples(config_text);
  const auto binary=sha256(contents(o.executable));
  if (raw.size()!=totals.size()) throw std::runtime_error("Incomplete fold coverage");
  long long events=0;
  for (const auto &[key,size] : totals)
  {
    const auto &c=raw.at(key);
    if (count_of(c,"Q,input")!=size || count_of(c,"Q,kept")+count_of(c,"Q,below_slice")+count_of(c,"Q,above_slice")!=size)
      throw std::runtime_error("Wrong event exposure "+key.first+"/"+key.second);
    events+=size;
    for (const auto &[k,n] : c) raw[{key.first,"all"}][k]+=n;
  }
  bool full=!partial;
  const auto exposure=load_exposure(config_text);
  for (const auto &[name,planned] : planned_segments())
    if (samples.at(name).nominal) {
      const auto input=count_of(raw[{name,"all"}],"Q,input");
      if(!matched && input!=planned*1000LL) full=false;
      for(const string arm:{"train","test","all"}) {
        const auto& v=exposure.at({name,arm});
        if(count_of(raw[{name,arm}],"Q,input")!=v.n) throw std::runtime_error("Segments differ from PHGenIntegral exposure for "+name+"/"+arm);
      }
    }
  const string label=full ? "nominal" : "preview";
  const auto uid=std::to_string(std::chrono::system_clock::now().time_since_epoch().count())+"-"+std::to_string(getpid());
  const auto draft=o.work/(".tables-"+uid), target=o.work/"tables", backup=o.work/("previous-"+uid);
  if (fs::is_symlink(target) || (fs::exists(target) && !fs::is_regular_file(target/"provenance.json")))
    throw std::runtime_error("Unrecognized tables directory "+target.string());
  if (!fs::create_directory(draft)) throw std::runtime_error("Cannot create staging directory");
  summarize(draft,raw,samples,label,exposure);
  std::ofstream meta;
  meta.exceptions(std::ios::failbit | std::ios::badbit);
  meta.open(draft/"provenance.json");
  meta << "{\n  \"input_mode\":\"" << (matched?"match":"segments") << "\",\n  \"binary_sha256\":\"" << binary << "\",\n  \"manifest_sha256\":\"" << sha256(text)
       << "\",\n  \"min_weight_exclusive\":" << number(o.weight) << ",\n  \"daughter_pt_min\":" << number(o.daughter_pt)
       << ",\n  \"config\":" << json_string(config_text) << ",\n  \"combined_label\":\"" << label
       << "\",\n  \"selection\":\"Run 29 eta07_z10. T: primary charged target decays, |G4 mother production z|<=10 cm, all stored mother eta. A: T with |etaV0|<1.1. R uses KFP |primary_vertex_z|<=10 cm independently. No truth daughter eta cut at any stage. Tracking Pair/A, selection F/Pair (BC0, MVTX, INTT, KFParticle and mass window), total F/T; fiducial correction A/(R+Xi)\","
       << "\n  \"input_events\":" << events << ",\n  \"segments\":" << segments << "\n}\n";
  meta.close();
  if (fs::exists(target)) fs::rename(target,backup);
  try { fs::rename(draft,target); }
  catch (...) { if (fs::exists(backup) && !fs::exists(target)) fs::rename(backup,target); throw; }
  std::cout << label << " " << segments << " segments, " << events << " events, tables in " << target << '\n';
}

int run_main(int argc,char **argv)
{
  ScanOptions o;
  o.executable=fs::canonical(argv[0]);
  o.config=o.executable.parent_path()/"run29.tsv";
  for (int i=1;i<argc;++i)
  {
    const string flag=argv[i];
    if (flag=="--merge-only") {o.merge_only=true; continue;}
    if (++i==argc) throw std::invalid_argument("Missing argument to "+flag);
    const string value=argv[i];
    if      (flag=="--work") o.work=value;
    else if (flag=="--manifest") o.manifest=value;
    else if (flag=="--config") o.config=value;
    else if (flag=="--chunk") o.chunk=as_int(value);
    else if (flag=="--shards") o.shards=as_int(value);
    else if (flag=="--shard") {o.shard=as_int(value); if (o.shard<0) throw std::invalid_argument("Negative shard");}
    else if (flag=="--min-weight") o.weight=as_double(value);
    else if (flag=="--daughter-pt") o.daughter_pt=as_double(value);
    else throw std::invalid_argument("Unknown option "+flag);
  }
  run(o);
  return 0;
}
}
