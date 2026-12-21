#pragma once
#include "analysis.h"
#include "exposure.h"
#include "../include/lfjet_csv.h"
#include <filesystem>
#include <map>
#include <string>

namespace lfmc
{
namespace fs = std::filesystem;
struct Sample
{
  double sigma, lo, hi, raw_cap;
  bool nominal;
};
using Samples = std::map<std::string,Sample>;
using Exposure = std::pair<std::string,std::string>; // sample and cross-validation fold
using Raw = std::map<Exposure,Counts>;

struct ScanOptions
{
  fs::path manifest, work, config, executable;
  double weight = 15, daughter_pt = 0;
  int chunk = 50, shard = -1, shards = 1;
  bool merge_only = false;
};
Samples read_samples(const std::string &text);
long long count_of(const Counts &counts, const std::string &key);
void summarize(const fs::path &directory, const Raw &raw, const Samples &config, const std::string &label, const Weights &exposure);
void run(const ScanOptions &options);
std::string read_text(const fs::path &path);
void publish_counts(const ScanOptions &options,Raw &raw,const std::map<Exposure,long long> &totals,
                    std::size_t segments,const string &config,const string &inputs,bool matched,bool partial);
int matching_main(int argc,char **argv);
int run_main(int argc,char **argv);
}
