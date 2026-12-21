#include "../mc/campaign.h"
#include "../mc/manifest.h"
#include "../mc/raw_input.h"
#include <TUUID.h>
#include <iostream>
#include <regex>
#include <set>
#include <fcntl.h>
#include <sys/file.h>
#include <unistd.h>

namespace lfmc
{
namespace
{
constexpr int exposure = 1000;
constexpr char output_root[]="/sphenix/u/xyu3/hftg01/LFJet/pp_sim_run28";
string pad(int i) { return std::to_string(1000000+i).substr(1); }

struct Block
{
  int begin,end; // half-open
  fs::path path;
};

std::vector<Block> blocks(const fs::path &folder,int planned)
{
  static const std::regex pattern("matched_([0-9]{6})_([0-9]{6})[.]root");
  std::vector<Block> result;
  if (!fs::exists(folder)) return result;
  for (const auto &entry:fs::directory_iterator(folder))
  {
    const auto name=entry.path().filename().string();
    std::smatch match;
    if (!std::regex_match(name,match,pattern)) continue;
    const int first=as_int(match[1]), end=as_int(match[2])+1;
    if (first>=end || end>planned || !fs::is_regular_file(entry.symlink_status()))
      throw std::runtime_error("Invalid matched file "+name);
    result.push_back({first,end,entry.path()});
  }
  std::sort(result.begin(),result.end(),[](const auto &a,const auto &b){return a.begin<b.begin;});
  for (std::size_t i=1;i<result.size();++i)
    if (result[i-1].end>result[i].begin) throw std::runtime_error("Overlapping segment blocks in "+folder.string());
  return result;
}

void visit_block(const Block &block,const string &sample,double threshold,
                 const std::function<void(const MatchEvent&,const std::vector<MatchedV0>&,
                                          const std::vector<MatchedOS>&)> &consume)
{
  std::vector<int> entries(block.end-block.begin,0);
  read_match(block.path.string(),sample,expected_code,threshold,
    [&](const auto &e,const auto &v,const auto &os) {
      if (e.segment<block.begin || e.segment>=block.end) throw std::runtime_error("Wrong segment in "+block.path.string());
      ++entries.at(e.segment-block.begin);
      if (consume) consume(e,v,os);
    });
  for (auto n:entries) if (n!=exposure) throw std::runtime_error("Wrong match event count in "+block.path.string());
}

struct Pending
{
  fs::path path;
  ~Pending(){ std::error_code ec; fs::remove(path,ec); }
};

void build_blocks(const fs::path &base,const string &sample,const string &source,
                  int first,int count,int chunk,double threshold)
{
  const auto plan=planned_segments();
  if (!plan.count(sample)) throw std::runtime_error("Choose MB, Jet5GeV, Jet8GeV, Jet12GeV or Jet20GeV");
  const auto planned=plan.at(sample);
  if (first<0 || first>=planned || count==0 || count < -1 || count>planned-first ||
      chunk<1 || chunk>1000 || (source!="segments" && source!="merged"))
    throw std::runtime_error("Invalid input mode, range or block size");
  const auto stop=count<0?planned:first+count;
  const auto folder=base/sample/"match";
  if (!fs::is_directory(base/sample)) throw std::runtime_error("Missing sample "+sample);
  fs::create_directories(folder);
  std::unique_ptr<MergedReader> merged;
  if (source=="merged")
  {
    merged=std::make_unique<MergedReader>((base/sample/"merge").string(),sample,expected_code);
    if (merged->segments()<stop) throw std::runtime_error("Merged sample does not cover requested range");
  }
  for (int begin=first;begin<stop;begin+=chunk)
  {
    const int end=std::min(begin+chunk,stop);
    Block block{begin,end,folder/("matched_"+pad(begin)+"_"+pad(end-1)+".root")};
    for (auto &other:blocks(folder,planned))
      if (other.begin<end && other.end>begin && other.path!=block.path)
        throw std::runtime_error("Requested output overlaps "+other.path.string());
    if (fs::exists(block.path))
    {
      visit_block(block,sample,threshold,{});
      std::cout<<"Verified existing "<<block.path<<'\n';
      continue;
    }
    Pending temp{block.path.string()+".partial."+TUUID().AsString()};
    {
      MatchWriter writer(temp.path.string(),sample,expected_code,threshold);
      for (int id=begin;id<end;++id)
      {
        const auto path=merged ? fs::path{} : raw::locate(base/sample,id).directory;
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
    visit_block({begin,end,temp.path},sample,threshold,{});
    // Protect against concurrent builders requesting overlapping but non-identical blocks.
    const int fd=::open((folder/".publish.lock").c_str(),O_CREAT|O_RDWR|O_NOFOLLOW,0600);
    if (fd<0) throw std::runtime_error("Cannot open match publication lock");
    try
    {
      if (flock(fd,LOCK_EX)) throw std::runtime_error("Cannot lock match directory");
      for (auto &other:blocks(folder,planned))
        if (other.begin<end && other.end>begin) throw std::runtime_error("Concurrent match output "+other.path.string());
      fs::create_hard_link(temp.path,block.path);
    }
    catch (...) {close(fd); throw;}
    close(fd);
    std::cout<<"Published "<<block.path<<" ("<<(end-begin)*exposure<<" events)"<<std::endl;
  }
}

void scan_matches(const fs::path &base,const ScanOptions &o,bool partial)
{
  if (o.work.empty()) throw std::runtime_error("Specify --work for match-based analysis");
  const auto config_text=read_text(o.config);
  const auto samples=read_samples(config_text);
  Raw raw;
  std::map<Exposure,long long> totals;
  std::ostringstream sources;
  std::size_t segments=0;
  for (const auto &entry:planned_segments())
  {
    const auto &sample=entry.first;
    const int planned=entry.second;
    const auto &s=samples.at(sample);
    const Cuts cuts{s.lo,s.hi,s.raw_cap,o.weight,o.daughter_pt};
    const auto inputs=blocks(base/sample/"match",planned);
    int covered=0;
    for (const auto &b:inputs) covered+=b.end-b.begin;
    if (!partial && covered!=planned)
      throw std::runtime_error(sample+": missing matched segments, got "+std::to_string(covered)+"/"+std::to_string(planned));
    segments+=covered;
    for (const auto &b:inputs)
    {
      sources<<b.path.string()<<'\t'<<fs::file_size(b.path)<<'\t'<<static_cast<long long>(fs::last_write_time(b.path).time_since_epoch().count())<<'\n';
      for (int id=b.begin;id<b.end;++id) totals[{sample,id%2?"test":"train"}]+=exposure;
      visit_block(b,sample,o.weight,[&](const auto &e,const auto &v,const auto &os) {
        analyze_match(raw[{sample,e.segment%2?"test":"train"}],e,v,os,cuts);
      });
    }
  }
  if (!segments) throw std::runtime_error("No matched blocks in "+base.string());
  fs::create_directories(o.work);
  publish_counts(o,raw,totals,segments,config_text,sources.str(),true,partial);
}
}

int matching_main(int argc,char **argv)
{
  const bool build=string(argv[1])=="match";
  ScanOptions o;
  o.executable=fs::canonical(argv[0]);
  o.config=o.executable.parent_path()/"run28.tsv";
  fs::path root=output_root;
  string source="merged",sample;
  int first=0,count=-1,chunk=500;
  bool partial=false;
  for (int i=2;i<argc;++i)
  {
    const string flag=argv[i];
    if (!build && flag=="--partial") { partial=true; continue; }
    if (++i>=argc) throw std::runtime_error("Missing argument for "+flag);
    const string value=argv[i];
    if (flag=="--root") root=value;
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
  if (build) build_blocks(root,sample,source,first,count,chunk,o.weight);
  else scan_matches(root,o,partial);
  return 0;
}
}
