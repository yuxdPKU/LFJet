#ifndef LAMBDA_KS_JET_MERGED_RUN_INPUTS_H
#define LAMBDA_KS_JET_MERGED_RUN_INPUTS_H

#include <TChain.h>
#include <TError.h>
#include <TString.h>
#include <TSystem.h>

#include <algorithm>
#include <array>
#include <ctime>
#include <fstream>
#include <initializer_list>
#include <stdexcept>
#include <vector>

namespace lambda_ks_jet
{
inline constexpr char default_dataset[] = "merged_root_calofitting";
inline constexpr char data_base[] = "/sphenix/u/xyu3/hftg01/LFJet";

inline constexpr std::array<int, 7> jet_radii = {2, 3, 4, 5, 6, 7, 8};

inline bool is_run3oo(const TString &input_dir)
{
  const TString components = TString("/") + input_dir + "/";
  return components.Contains("/run3oo/");
}

inline const std::vector<int> &production_runs(const TString &input_dir)
{
  static const std::vector<int> pp_runs = {
      79510, 79511, 79512, 79513, 79514, 79515, 79516, 79527, 79528, 79529,
      79530, 79564, 79566, 79567, 79569, 79571, 79572, 80858, 80859, 80864,
      80866, 80878, 80879, 80880, 80891, 80892, 80893, 80895, 80901, 80902,
      80904, 80905, 80906, 80908, 80909, 80915, 81556, 81558, 81566, 81575,
      81577, 81580, 81581, 81583, 81584, 81585, 81586, 81600, 81601, 81609
  };
  static const std::vector<int> oo_runs = {
      82653, 82672, 82673, 82674, 82680, 82684, 82685, 82686, 82687,
      82688, 82689, 82690, 82699, 82700, 82701, 82702, 82703
  };
  return is_run3oo(input_dir) ? oo_runs : pp_runs;
}

inline std::vector<int> read_run_list(const char *caller, const char *path, const TString &input_dir)
{
  if (!path || !*path) return production_runs(input_dir);
  std::ifstream input(path);
  std::vector<int> runs;
  int run = 0;
  while (input >> run)
  {
    if (run <= 0 || std::find(runs.begin(), runs.end(), run) != runs.end())
    {
      Error(caller, "Invalid or duplicate run %d in %s", run, path);
      return {};
    }
    runs.push_back(run);
  }
  if (runs.empty() || !input.eof())
  {
    Error(caller, "Cannot read a nonempty run list from %s", path);
    return {};
  }
  return runs;
}

inline TString input_directory(const char *input)
{
  const TString path = TString(input).Strip(TString::kTrailing, '/');
  if (path == "merged_root_jetcalo" || path == "merged_root_calofitting")
    return TString::Format("%s/run3pp/%s", data_base, path.Data());
  if (path == "run3pp/merged_root_jetcalo" || path == "run3pp/merged_root_calofitting" ||
      path == "run3oo/merged_root_jetcalo" || path == "run3oo/merged_root_calofitting")
    return TString::Format("%s/%s", data_base, path.Data());
  return path;
}

inline TString figure_tag()
{
  const TString tag = gSystem->Getenv("V0_JET_FIGURE_TAG");
  if (!tag.IsNull())
  {
    if (tag.Contains("/") || tag == "." || tag == "..")
      throw std::runtime_error("V0_JET_FIGURE_TAG must be a single directory name");
    return tag;
  }
  constexpr int beijing_utc_offset = 8 * 60 * 60;
  const std::time_t beijing = std::time(nullptr) + beijing_utc_offset;
  const auto *date = std::gmtime(&beijing);
  char formatted[9];
  if (!date || !std::strftime(formatted, sizeof(formatted), "%Y%m%d", date))
    throw std::runtime_error("Could not determine the figure date");
  return formatted;
}

inline TString analysis_directory(const TString &input_dir, const char *stage)
{
  TString mode = gSystem->BaseName(input_dir.Data());
  constexpr char prefix[] = "merged_root_";
  if (mode.BeginsWith(prefix)) mode.Remove(0, sizeof(prefix) - 1);
  const char *dataset = is_run3oo(input_dir) ? "run3oo" : "run3pp";
  if (input_dir.Contains("/run3pp/merge/") || input_dir.Contains("/run3oo/merge/"))
    return TString("out/data/") + mode + "/" + dataset + "/" + stage;
  if (mode == "calofitting") return TString("out/data/") + figure_tag() + "/" + dataset + "/" + stage;
  return TString("out/data/") + figure_tag() + "/" + dataset + "/" + mode + "/" + stage;
}

inline TString qa_directory(const TString &input_dir, const char *channel)
{
  return analysis_directory(input_dir, "QA") + "/" + channel;
}

inline TString file_pattern(const TString &input_dir, const char *channel)
{
  return TString::Format("%s/all_%s_reco_%%d.root", input_dir.Data(), channel);
}

inline TString file_for_run(TString pattern, int run)
{
  return pattern.ReplaceAll("%d", TString::Format("%d", run));
}

inline std::vector<int> available_runs(const char *caller, std::initializer_list<TString> patterns,
                                       const std::vector<int> &requested)
{
  std::vector<int> runs;
  for (const int run : requested)
  {
    bool available = true;
    for (const auto &pattern : patterns)
    {
      const TString path = file_for_run(pattern, run);
      if (!gSystem->AccessPathName(path.Data(), kReadPermission)) continue;
      Warning(caller, "Skipping run %d: missing or unreadable %s", run, path.Data());
      available = false;
      break;
    }
    if (available) runs.push_back(run);
  }
  if (runs.empty())
    Error(caller, "No runs have all required inputs for %s", patterns.begin()->Data());
  else
    Info(caller, "Using %zu of %zu runs for %s", runs.size(), requested.size(), patterns.begin()->Data());
  return runs;
}

inline bool add_runs(TChain &tree, const char *caller, const TString &pattern, const std::vector<int> &runs)
{
  for (int run : runs)
  {
    const TString path = file_for_run(pattern, run);
    if (tree.Add(path.Data(), 0) > 0) continue;
    Error(caller, "Cannot read %s from %s", tree.GetName(), path.Data());
    return false;
  }
  return true;
}

inline TString format_runs(const std::vector<int> &runs)
{
  TString list;
  for (int run : runs)
  {
    if (!list.IsNull()) list += " ";
    list += TString::Format("%d", run);
  }
  return list;
}
}

#endif
