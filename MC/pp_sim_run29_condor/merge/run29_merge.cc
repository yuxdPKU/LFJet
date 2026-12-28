// One process per sample and channel. Never publish a partial result.
#include "merge_trees.h"
#include <boost/json/src.hpp>
#include <TUUID.h>
#include <filesystem>
#include <fstream>
#include <iostream>
#include <set>
#include <sstream>
#include <fcntl.h>
#include <sys/file.h>
#include <unistd.h>

namespace lfmerge
{
namespace fs = std::filesystem;
namespace json = boost::json;
using std::string;
constexpr char digest[]="59b481c90777ad4b75a680e6dfab63302df2a165a4e44ab2d29c5e4ad7c4065d";
const std::map<string,string> generators{{"MB","pythia8_Detroit"},{"Jet10GeV","pythia8_Jet10"},
    {"Jet12GeV","pythia8_Jet12"},{"Jet20GeV","pythia8_Jet20"}};
const std::set<string> channels{"pipi_reco","ppi_reco","pipi_likesign_reco","ppi_likesign_reco",
                               "jet_reco","mctruth","mc_track_match","vertex_qa"};

string padded(int i,int width)
{
  string s=std::to_string(i);
  if (int(s.size())<width) s.insert(0,width-s.size(),'0');
  return s;
}
string filename(const string &channel,int id)
{
  return "outputKFParticle_"+channel+"_00000029_"+padded(id,5)+"_00000.root";
}
void require(bool ok,const string &message)
{
  if (!ok) throw std::runtime_error(message);
}

struct Pending
{
  fs::path path;
  explicit Pending(const fs::path &dst):path(dst.string()+".partial."+TUUID().AsString()) {}
  ~Pending(){std::error_code ec; fs::remove(path,ec);}
  void commit(const fs::path &dst)
  {
    // A same-directory hard link cannot overwrite a pre-existing destination.
    fs::create_hard_link(path,dst);
  }
};

struct FileLock
{
  int fd;
  explicit FileLock(const fs::path &p):fd(::open(p.c_str(),O_CREAT|O_RDWR|O_NOFOLLOW,0600))
  {
    if (fd<0 || flock(fd,LOCK_EX)!=0) throw std::runtime_error("Cannot lock "+p.string());
  }
  ~FileLock(){close(fd);}
};

struct Product
{
  std::uintmax_t bytes=0;
  std::map<string,long long> entries;
};
Product product(const json::object &marker, const string &channel, int segment)
{
  Product p;
  const auto &counts=marker.at("output_entries").as_object();
  if (channel=="mctruth")
    for (const auto *name:{"truth_jet","truth_v0","hepmc_v0","decay_finder"})
      p.entries[name]=counts.at(name).as_int64();
  else if (channel=="mc_track_match") p.entries["TrackTruthMatches"]=counts.at("TrackTruthMatches").as_int64();
  else if (channel=="jet_reco") p.entries["jettree"]=counts.at("jet_events").as_int64();
  else if (channel=="vertex_qa") p.entries["VertexQA"]=counts.at("vertex_qa").as_int64();
  else p.entries["DecayTree"]=counts.at(channel).as_int64();
  for (const auto &item:p.entries) require(item.second>=0,"Invalid count for "+item.first);
  const auto &files=marker.at("files").as_object();
  const auto it=files.find(channel+"/"+filename(channel,segment));
  if (it==files.end())
    require(p.entries.count("DecayTree") && p.entries.at("DecayTree")==0,"Missing required file for "+channel);
  else
  {
    const auto size=it->value().as_int64();
    require(size>0,"Nonpositive file size in marker");
    p.bytes=size;
  }
  return p;
}

void validate(const json::object &m,const string &sample,int id)
{
  require(m.at("schema_version").as_int64()==2 && m.at("sample").as_string()==sample &&
          m.at("physical_sample").as_string()==generators.at(sample) &&
          m.at("code_digest").as_string()==digest && m.at("run").as_int64()==29 &&
          m.at("inputs").as_object().size()==6 && m.at("segment").as_int64()==id && m.at("events").as_int64()==1000 &&
          m.at("output_entries").as_object().at("truth_jet").as_int64()==1000,
          "Inconsistent marker for "+sample+"/"+std::to_string(id));
  std::size_t found=0;
  for (const auto &c:channels) if (product(m,c,id).bytes) ++found;
  require(m.at("files").as_object().size()==found,"Unrecognized output in segment "+std::to_string(id));
}

// Preserve all original marker data in a single sample-local manifest before
// the numeric directories are retired. Seven workers share this one snapshot.
void prepare(const fs::path &dir,const string &sample,const fs::path &index,int expected)
{
  FileLock lock(dir/"merge"/".index.lock");
  if (fs::exists(index)) return;
  for (int i=0;i<expected;++i)
    require(fs::is_regular_file(fs::symlink_status(dir/"manifests"/(padded(i,6)+".json"))),
            "Production incomplete or no archived index. Missing segment "+padded(i,6));
  Pending pending(index);
  std::ofstream output;
  output.exceptions(std::ios::failbit|std::ios::badbit);
  output.open(pending.path);
  for (int i=0;i<expected;++i)
  {
    const auto file=dir/"manifests"/(padded(i,6)+".json");
    std::ifstream in(file);
    require(bool(in),"Unreadable "+file.string());
    std::ostringstream data;
    data<<in.rdbuf();
    const auto m=json::parse(data.str());
    validate(m.as_object(),sample,i);
    output<<json::serialize(m)<<'\n';
  }
  output.close();
  pending.commit(index);
}

fs::path input_path(const fs::path &dir,const string &channel,int id,const Product &item)
{
  const auto base=fs::path(channel)/filename(channel,id);
  const auto flat=dir/base, nested=dir/padded(id,6)/base;
  const auto has_flat=fs::exists(fs::symlink_status(flat)), has_nested=fs::exists(fs::symlink_status(nested));
  if (!item.bytes)
  {
    require(!has_flat && !has_nested,"Unlisted optional file "+base.string());
    return {};
  }
  require(has_flat!=has_nested,"Expected one source for "+base.string()+". Check migration state.");
  const auto &source=has_flat?flat:nested;
  require(fs::is_regular_file(fs::symlink_status(source)) && fs::file_size(source)==item.bytes,
          "File size or type mismatch "+source.string());
  return source;
}

void execute(const fs::path &dir,const string &channel,int expected)
{
  const string sample=dir.filename().string();
  const auto folder=dir/"merge"/(expected==5000?"wave1_20000":expected==10000?"full_40000":"validation"), index=folder/"segments.jsonl";
  const bool index_only=channel=="--index";
  require(generators.count(sample) && (index_only || channels.count(channel)),"Invalid Run 29 sample/channel");
  require(fs::is_directory(folder),"Missing merge directory");
  const auto dst=folder/("all_"+channel+"_29.root");
  require(index_only || !fs::exists(fs::symlink_status(dst)),"Output already exists, refusing overwrite");
  if (!fs::exists(index)) prepare(dir,sample,index,expected);
  require(fs::is_regular_file(fs::symlink_status(index)),"Unsafe or missing index");
  std::ifstream in(index);
  require(bool(in),"Cannot read "+index.string());
  std::vector<Product> inputs;
  string line;
  for (int i=0;i<expected;++i)
  {
    require(bool(std::getline(in,line)),"Incomplete index at "+padded(i,6));
    auto v=json::parse(line);
    validate(v.as_object(),sample,i);
    if (!index_only) inputs.push_back(product(v.as_object(),channel,i));
  }
  require(!std::getline(in,line) && in.eof(),"Unexpected extra or unreadable index records");
  std::cout<<sample<<" verified "<<expected<<" indexed segments"<<std::endl;
  if (index_only) return;

  Pending pending(dst);
  Writer writer(pending.path.string(),sample,channel,digest);
  const char *scratch=std::getenv("_CONDOR_SCRATCH_DIR");
  const fs::path local=scratch ? fs::path(scratch) : fs::temp_directory_path();
  int present=0;
  for (int i=0;i<expected;++i)
  {
    const auto source=input_path(dir,channel,i,inputs.at(i));
    if (source.empty()) writer.append(i,1000,"",inputs[i].entries);
    else
    {
      // One local input at a time avoids random reads of many small Lustre files.
      Pending cached(local/"lfjet-merge-input");
      fs::copy_file(source,cached.path);
      require(fs::file_size(cached.path)==inputs[i].bytes,"Incomplete copy "+source.string());
      writer.append(i,1000,cached.path.string(),inputs[i].entries);
      ++present;
    }
    if ((i+1)%500==0) std::cout<<"Processed "<<i+1<<"/"<<expected<<std::endl;
  }
  writer.finish();
  pending.commit(dst);
  std::cout<<"Published "<<dst<<" from "<<present<<" files and "<<expected<<" segments\n";
}
}

#ifndef LFJET_MERGE_TEST
int main(int argc,char **argv)
{
  try
  {
    if (argc!=4) throw std::runtime_error("Usage: run29_merge SAMPLE_DIRECTORY {--index|CHANNEL} {wave1_20000|full_40000|validation}");
    const auto dir=std::filesystem::canonical(argv[1]);
    const std::string tag=argv[3];
    int n=tag=="wave1_20000"?5000:tag=="full_40000"?10000:tag=="validation"?1:0;
    if(!n)throw std::runtime_error("unknown merge tag");
    lfmerge::execute(dir,argv[2],n);
    return 0;
  }
  catch (const std::exception &error)
  {
    std::cerr<<"Run 29 merge failed: "<<error.what()<<'\n';
    return 1;
  }
}
#endif
