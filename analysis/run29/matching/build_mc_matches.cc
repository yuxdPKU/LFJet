#include "../mc/campaign.h"
#include "../geometric_acceptance/mother_counts.h"
#include "../mc/manifest.h"
#include <TUUID.h>
#include <algorithm>
#include <fstream>
#include <iostream>
#include <numeric>
#include <regex>
#include <fcntl.h>
#include <sys/file.h>
#include <unistd.h>

namespace lfmc
{
namespace
{
constexpr int exposure = 1000;
constexpr char output_root[]="/sphenix/u/xyu3/hftg01/LFJet/pp_sim_run29";
string pad(int i) { return std::to_string(1000000+i).substr(1); }

fs::path sample_folder(const fs::path &base,const string &sample,const char *stage,const string &snapshot)
{
  const auto path=base/sample/stage;
  return snapshot.empty() ? path : path/(snapshot+(std::string(stage)=="match" ? "_eta07_z10" : ""));
}

std::vector<int> segment_ids(const fs::path &base,const string &sample,const string &snapshot,int planned)
{
  if (snapshot.empty())
  {
    std::vector<int> result(planned);
    std::iota(result.begin(),result.end(),0);
    return result;
  }
  const auto list=sample_folder(base,sample,"merge",snapshot)/"segment_list.txt";
  if (!fs::is_regular_file(fs::symlink_status(list)))
    throw std::runtime_error("Missing snapshot segment list "+list.string());
  std::ifstream input(list);
  if (!input) throw std::runtime_error("Cannot read snapshot segment list "+list.string());
  std::vector<int> result;
  string line;
  while (std::getline(input,line))
  {
    if (line.size()!=6 || line.find_first_not_of("0123456789")!=string::npos)
      throw std::runtime_error("Expected a six-digit segment ID in "+list.string());
    const int id=as_int(line);
    if (id>=planned || (!result.empty() && id<=result.back()))
      throw std::runtime_error("Duplicate, unordered or out-of-range snapshot segment "+line+" in "+list.string());
    result.push_back(id);
  }
  if (!input.eof()) throw std::runtime_error("Cannot read entire snapshot segment list "+list.string());
  return result;
}

struct Block
{
  int begin,end; // half-open positions in the selected segment list
  fs::path path;
};

std::vector<Block> blocks(const fs::path &folder,const std::vector<int> &ids,bool strict)
{
  static const std::regex pattern("matched_([0-9]{6})_([0-9]{6})[.]root");
  std::vector<Block> result;
  if (!fs::exists(folder)) return result;
  for (const auto &entry:fs::directory_iterator(folder))
  {
    const auto name=entry.path().filename().string();
    std::smatch match;
    if (!std::regex_match(name,match,pattern))
    {
      if (strict && entry.path().extension()==".root")
        throw std::runtime_error("Unexpected ROOT file in snapshot match directory: "+entry.path().string());
      continue;
    }
    const int first_id=as_int(match[1]), last_id=as_int(match[2]);
    const auto first=std::lower_bound(ids.begin(),ids.end(),first_id);
    const auto last=std::lower_bound(ids.begin(),ids.end(),last_id);
    if (first==ids.end() || last==ids.end() || *first!=first_id || *last!=last_id || first>last ||
        !fs::is_regular_file(entry.symlink_status()))
      throw std::runtime_error("Invalid matched file for the selected segments: "+entry.path().string());
    result.push_back({static_cast<int>(first-ids.begin()),static_cast<int>(last-ids.begin()+1),entry.path()});
  }
  std::sort(result.begin(),result.end(),[](const auto &a,const auto &b){return a.begin<b.begin;});
  for (std::size_t i=1;i<result.size();++i)
    if (result[i-1].end>result[i].begin) throw std::runtime_error("Overlapping segment blocks in "+folder.string());
  return result;
}

void visit_block(const Block &block,const std::vector<int> &ids,const string &sample,double threshold,
                 const std::function<void(const MatchEvent&,const std::vector<MatchedV0>&,
                                          const std::vector<MatchedOS>&)> &consume)
{
  int position=block.begin, entries=0;
  read_match(block.path.string(),sample,expected_code,threshold,
    [&](const auto &e,const auto &v,const auto &os) {
      if (position==block.end || e.segment!=ids[position])
        throw std::runtime_error("Wrong segment or event count in "+block.path.string()+
                                 " at segment "+pad(e.segment));
      if (++entries==exposure) {++position; entries=0;}
      if (consume) consume(e,v,os);
    });
  if (position!=block.end) throw std::runtime_error("Incomplete matched exposure in "+block.path.string());
}

struct Pending
{
  fs::path path;
  ~Pending(){ std::error_code ec; fs::remove(path,ec); }
};

void build_blocks(const fs::path &base,const string &sample,const string &source,const string &snapshot,
                  int first,int count,int chunk,double threshold)
{
  const auto plan=planned_segments();
  if (!plan.count(sample)) throw std::runtime_error("Choose MB, Jet10GeV, Jet12GeV or Jet20GeV");
  const auto ids=segment_ids(base,sample,snapshot,plan.at(sample));
  const int size=static_cast<int>(ids.size());
  if (first<0 || first>=size || count==0 || count < -1 || count>size-first ||
      chunk<1 || chunk>1000 || (source!="segments" && source!="merged"))
    throw std::runtime_error("Invalid input mode, range or block size");
  const auto stop=count<0?size:first+count;
  const auto folder=sample_folder(base,sample,"match",snapshot);
  if (!fs::is_directory(base/sample)) throw std::runtime_error("Missing sample "+sample);
  fs::create_directories(folder);
  std::unique_ptr<MergedReader> merged;
  if (source=="merged")
  {
    merged=std::make_unique<MergedReader>(sample_folder(base,sample,"merge",snapshot).string(),sample,expected_code);
    if (!snapshot.empty() && merged->segment_ids()!=ids)
      throw std::runtime_error("Merged sample IDs differ from snapshot segment_list.txt for "+sample);
    if (snapshot.empty() && (merged->segments()<stop || merged->segment_ids()[stop-1]!=stop-1))
      throw std::runtime_error("Merged sample does not cover requested range");
  }
  for (int begin=first;begin<stop;begin+=chunk)
  {
    const int end=std::min(begin+chunk,stop);
    Block block{begin,end,folder/("matched_"+pad(ids[begin])+"_"+pad(ids[end-1])+".root")};
    for (auto &other:blocks(folder,ids,!snapshot.empty()))
      if (other.begin<end && other.end>begin && other.path!=block.path)
        throw std::runtime_error("Requested output overlaps "+other.path.string());
    if (fs::exists(block.path))
    {
      visit_block(block,ids,sample,threshold,{});
      std::cout<<"Verified existing "<<block.path<<'\n';
      continue;
    }
    Pending temp{block.path.string()+".partial."+TUUID().AsString()};
    {
      MatchWriter writer(temp.path.string(),sample,expected_code,threshold);
      for (int position=begin;position<end;++position)
      {
        const int id=ids[position];
        const auto path=base/sample/pad(id);
        if (!merged) verify_source_segment(path.string(),sample,id);
        const auto events=merged?merged->read(id,exposure):read_segment(path.string(),id,exposure);
        if (events.size()!=exposure) throw std::runtime_error("Wrong input event count");
        for (const auto &[key,input]:events)
        {
          auto rec=match_event(input,id,threshold);
          writer.write(rec.event,rec.mothers,rec.candidates);
        }
      }
      writer.finish();
    }
    visit_block({begin,end,temp.path},ids,sample,threshold,{});
    // Protect against concurrent builders requesting overlapping but non-identical blocks.
    const int fd=::open((folder/".publish.lock").c_str(),O_CREAT|O_RDWR|O_NOFOLLOW,0600);
    if (fd<0) throw std::runtime_error("Cannot open match publication lock");
    try
    {
      if (flock(fd,LOCK_EX)) throw std::runtime_error("Cannot lock match directory");
      for (auto &other:blocks(folder,ids,!snapshot.empty()))
        if (other.begin<end && other.end>begin) throw std::runtime_error("Concurrent match output "+other.path.string());
      fs::create_hard_link(temp.path,block.path);
    }
    catch (...) {close(fd); throw;}
    close(fd);
    std::cout<<"Published "<<block.path<<" ("<<(end-begin)*exposure<<" events)"<<std::endl;
  }
}

void scan_matches(const fs::path &base,const ScanOptions &o,bool partial,const string &snapshot)
{
  if (o.work.empty()) throw std::runtime_error("Specify --work for match-based analysis");
  const auto config_text=read_text(o.config);
  const auto samples=read_samples(config_text);
  Raw raw;
  std::map<Exposure,long long> totals;
  std::ostringstream sources, audit;
  audit<<"sample,region,species,axis,bin,T,T2,A,fold,eta_low,eta_high\n";
  std::size_t segments=0;
  struct SampleMatches
  {
    std::vector<int> ids;
    std::vector<Block> inputs;
  };
  std::map<string,SampleMatches> matches;
  for (const auto &[sample,planned]:planned_segments())
  {
    auto ids=segment_ids(base,sample,snapshot,planned);
    auto inputs=blocks(sample_folder(base,sample,"match",snapshot),ids,!snapshot.empty());
    int covered=0;
    for (const auto &b:inputs) covered+=b.end-b.begin;
    if ((!partial || !snapshot.empty()) && static_cast<std::size_t>(covered)!=ids.size())
      throw std::runtime_error(sample+": missing matched segments, got "+std::to_string(covered)+"/"+std::to_string(ids.size()));
    segments+=covered;
    matches.emplace(sample,SampleMatches{std::move(ids),std::move(inputs)});
  }
  if (!segments) throw std::runtime_error("No matched blocks in "+base.string());
  for (const auto &[sample,input]:matches)
  {
    const auto &[ids,blocks]=input;
    const auto truth_path=sample_folder(base,sample,"merge",snapshot)/"all_mctruth_29.root";
    const auto &s=samples.at(sample);
    const Cuts cuts{s.lo,s.hi,s.raw_cap,o.weight,o.daughter_pt};
    MotherCounts generated(truth_path.string(),sample,s.lo,s.hi);
    sources<<truth_path.string()<<'\t'<<fs::file_size(truth_path)<<'\t'<<fs::last_write_time(truth_path).time_since_epoch().count()<<'\n';
    if (!snapshot.empty())
    {
      sources<<snapshot<<'\t'<<sample;
      for (const int id:ids) sources<<'\t'<<pad(id);
      sources<<'\n';
    }
    for (const auto &b:blocks)
    {
      sources<<b.path.string()<<'\t'<<fs::file_size(b.path)<<'\t'<<static_cast<long long>(fs::last_write_time(b.path).time_since_epoch().count())<<'\n';
      for (int position=b.begin;position<b.end;++position)
        totals[{sample,ids[position]%2?"test":"train"}]+=exposure;
      visit_block(b,ids,sample,o.weight,[&](const auto &e,const auto &v,const auto &os) {
        auto &counts=raw[{sample,e.segment%2?"test":"train"}];
        generated.consume(e,counts,cuts);
        analyze_match(counts,e,v,os,cuts);
      });
    }
    generated.finish(audit);
  }
  fs::create_directories(o.work);
  if ((snapshot=="full_40000" && (segments!=40000 || partial)) ||
      (snapshot=="wave1_20000" && (segments!=20000 || partial)))
    throw std::runtime_error("Wrong exposure for this Run 29 snapshot");
  publish_counts(o,raw,totals,segments,config_text,sources.str(),true,partial || (snapshot!="wave1_20000" && snapshot!="full_40000"));
  std::ofstream check(o.work/"tables"/"mother_eta_counts.csv");
  check.exceptions(std::ios::failbit|std::ios::badbit);
  check<<audit.str();
}
}

int matching_main(int argc,char **argv)
{
  const bool build=string(argv[1])=="match";
  ScanOptions o;
  o.executable=fs::canonical(argv[0]);
  o.config=o.executable.parent_path()/"run29.tsv";
  fs::path root=output_root;
  string source="merged",sample,snapshot;
  int first=0,count=-1,chunk=500;
  bool partial=false;
  for (int i=2;i<argc;++i)
  {
    const string flag=argv[i];
    if (!build && flag=="--partial") { partial=true; continue; }
    if (++i>=argc) throw std::runtime_error("Missing argument for "+flag);
    const string value=argv[i];
    if (flag=="--root") root=value;
    else if (flag=="--snapshot")
    {
      if (value.empty() || value.find_first_not_of("ABCDEFGHIJKLMNOPQRSTUVWXYZabcdefghijklmnopqrstuvwxyz0123456789_-")!=string::npos)
        throw std::runtime_error("Invalid snapshot name "+value);
      snapshot=value;
    }
    else if (flag=="--min-weight") o.weight=as_double(value);
    else if (build && flag=="--sample") sample=value;
    else if (build && flag=="--source") source=value;
    else if (build && flag=="--first") first=as_int(value);
    else if (build && flag=="--count") count=as_int(value);
    else if (build && flag=="--chunk") chunk=as_int(value);
    else if (!build && flag=="--work") o.work=value;
    else if (!build && flag=="--config") o.config=value;
    else if (!build && flag=="--daughter-pt") o.daughter_pt=as_double(value);
    else throw std::runtime_error("Unknown option "+flag);
  }
  if (!std::isfinite(o.weight) || o.weight<0 || !std::isfinite(o.daughter_pt) || o.daughter_pt<0)
    throw std::runtime_error("Invalid matching or acceptance threshold");
  if (build) build_blocks(root,sample,source,snapshot,first,count,chunk,o.weight);
  else scan_matches(root,o,partial,snapshot);
  return 0;
}
}
