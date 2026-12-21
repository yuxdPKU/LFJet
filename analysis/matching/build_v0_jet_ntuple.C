#include "../include/jet_event_matching.h"

#include <TBranch.h>
#include <TClass.h>
#include <TFile.h>
#include <TLeaf.h>
#include <TNamed.h>
#include <TParameter.h>
#include <TTree.h>

#include <algorithm>
#include <chrono>
#include <cstddef>
#include <filesystem>
#include <iostream>
#include <memory>
#include <sstream>
#include <stdexcept>
#include <string_view>
#include <unordered_map>
#include <unistd.h>

namespace
{
using namespace lambda_ks_jet;
namespace fs = std::filesystem;

class StagedFile
{
 public:
  explicit StagedFile(const std::string &destination)
  {
    const std::string pattern = destination + ".tmp.XXXXXX";
    std::vector<char> buffer(pattern.begin(), pattern.end());
    buffer.push_back('\0');
    const int fd = mkstemp(buffer.data());
    if (fd < 0) throw std::runtime_error("Cannot stage " + destination);
    close(fd);
    name = buffer.data();
  }
  ~StagedFile()
  {
    if (name.empty()) return;
    std::error_code ignored;
    fs::remove(name, ignored);
  }
  void publish(const std::string &destination)
  {
    fs::rename(name, destination);
    name.clear();
  }
  std::string name;
};

struct TreeSizeLimit
{
  const Long64_t previous = TTree::GetMaxTreeSize();
  TreeSizeLimit() { TTree::SetMaxTreeSize(std::numeric_limits<Long64_t>::max()); }
  ~TreeSizeLimit() { TTree::SetMaxTreeSize(previous); }
};

struct JetBranch
{
  TBranch &source;
  const std::string output_name;
  TClass *object_type = nullptr;
  EDataType value_type = kOther_t;
  void *object = nullptr;
  TLeaf *leaf = nullptr;
  std::string leaflist;
  std::vector<std::max_align_t> storage;

  explicit JetBranch(TBranch &branch)
    : source(branch), output_name("jet_" + std::string(branch.GetName()))
  {
    source.GetExpectedType(object_type, value_type);
    if (object_type)
    {
      object = object_type->New();
      if (!object) throw std::runtime_error("Cannot allocate branch " + output_name);
      source.SetAutoDelete(false);
      source.SetAddress(&object);
      return;
    }

    auto *leaves = source.GetListOfLeaves();
    leaf = leaves->GetEntries() == 1 ? static_cast<TLeaf *>(leaves->At(0)) : nullptr;
    if (!leaf || leaf->GetLeafCount() || leaf->GetLenStatic() < 1 || leaf->GetLenType() < 1 ||
        (std::string(leaf->GetTypeName()) == "Char_t" && value_type == kCharStar))
      throw std::runtime_error("Unsupported jet leaf layout for " + output_name);
    leaflist = source.GetTitle();
    const auto suffix = leaflist.find_first_of("[/");
    if (suffix == std::string::npos || leaflist.find('/') == std::string::npos)
      throw std::runtime_error("Missing ROOT leaf type for " + output_name);
    leaflist = output_name + leaflist.substr(suffix);
    const auto bytes = static_cast<std::size_t>(leaf->GetLenStatic()) * leaf->GetLenType();
    storage.resize((bytes + sizeof(std::max_align_t) - 1) / sizeof(std::max_align_t));
    source.SetAddress(storage.data());
  }

  ~JetBranch()
  {
    source.ResetAddress();
    if (object_type && object) object_type->Destructor(object);
  }

  void attach(TTree &destination)
  {
    if (destination.GetBranch(output_name.c_str()))
      throw std::runtime_error("KFP branch collides with " + output_name);
    TBranch *branch = object_type
        ? destination.Branch(output_name.c_str(), object_type->GetName(), &object, 32000, 0)
        : destination.Branch(output_name.c_str(), storage.data(), leaflist.c_str());
    if (!branch) throw std::runtime_error("Cannot write branch " + output_name);
  }

  const std::vector<float> &floats() const
  {
    if (!object_type || object_type != TClass::GetClass(typeid(std::vector<float>)))
      throw std::runtime_error("Expected vector<float> for " + output_name);
    return *static_cast<std::vector<float> *>(object);
  }

  int integer() const
  {
    if (value_type != kInt_t || !leaf || leaf->GetLenStatic() != 1)
      throw std::runtime_error("Expected scalar Int_t for " + output_name);
    return static_cast<int>(leaf->GetValue());
  }

  bool triggered() const
  {
    constexpr int bits[] = {12, 15, 20, 21, 22, 23, 32, 33, 34};
    if (object_type && object_type == TClass::GetClass(typeid(std::vector<int>)))
    {
      const auto &flags = *static_cast<std::vector<int> *>(object);
      if (flags.size() != 64) throw std::runtime_error("Expected 64 scaled trigger flags");
      for (int bit : bits) if (flags[bit] == 1) return true;
    }
    else
    {
      if (value_type != kInt_t || !leaf || leaf->GetLenStatic() != 64)
        throw std::runtime_error("Expected 64 scaled trigger flags");
      for (int bit : bits) if (leaf->GetValue(bit) == 1) return true;
    }
    return false;
  }
};

struct EligibleJet
{
  int index;
  Jet jet;
};

struct RadiusJets
{
  JetBranch *energy, *pt, *eta, *phi;
  std::vector<EligibleJet> eligible;

  void read()
  {
    const auto &energies = energy->floats(), &pts = pt->floats(), &etas = eta->floats(), &phis = phi->floats();
    if (energies.size() != pts.size() || etas.size() != pts.size() || phis.size() != pts.size())
      throw std::runtime_error("Mismatched jet vector sizes for " + energy->output_name);
    eligible.clear();
    for (std::size_t i = 0; i < pts.size(); ++i)
    {
      const Jet jet{pts[i], etas[i], phis[i]};
      if (eligible_jet(energies[i], jet)) eligible.push_back({static_cast<int>(i), jet});
    }
  }
};

struct RadiusMatches
{
  int nearest_index = -1;
  float nearest_pt = NAN;
  double nearest_deta = NAN, nearest_dphi = NAN, nearest_dr = NAN;
  std::vector<int> indices;
  std::vector<float> pt;
  std::vector<double> deta, dphi, dr;

  void attach(TTree &tree, int radius)
  {
    tree.Branch(match_branch("nearest_jet_index", radius), &nearest_index);
    tree.Branch(match_branch("nearest_jet_pt", radius), &nearest_pt);
    tree.Branch(match_branch("nearest_delta_eta", radius), &nearest_deta);
    tree.Branch(match_branch("nearest_delta_phi", radius), &nearest_dphi);
    tree.Branch(match_branch("nearest_delta_r", radius), &nearest_dr);
    tree.Branch(match_branch("all_pairs_jet_index", radius), &indices);
    tree.Branch(match_branch("all_pairs_jet_pt", radius), &pt);
    tree.Branch(match_branch("all_pairs_delta_eta", radius), &deta);
    tree.Branch(match_branch("all_pairs_delta_phi", radius), &dphi);
    tree.Branch(match_branch("all_pairs_delta_r", radius), &dr);
  }

  void fill(double eta, double phi, const std::vector<EligibleJet> &jets)
  {
    nearest_index = -1;
    nearest_pt = nearest_deta = nearest_dphi = nearest_dr = NAN;
    indices.clear(); pt.clear(); deta.clear(); dphi.clear(); dr.clear();
    for (const auto &entry : jets)
    {
      const auto pair = jet_pair(eta, phi, entry.jet);
      indices.push_back(entry.index);
      pt.push_back(entry.jet.pt);
      deta.push_back(pair.deta);
      dphi.push_back(pair.dphi);
      dr.push_back(pair.dr);
      if (nearest_index < 0 || pair.dr < nearest_dr)
      {
        nearest_index = entry.index;
        nearest_pt = entry.jet.pt;
        nearest_dr = pair.dr;
        nearest_deta = pair.deta;
        nearest_dphi = pair.dphi;
      }
    }
  }
};

struct IndexedJet
{
  std::uint64_t key;
  Long64_t entry;
};

std::vector<IndexedJet> index_jets(int run, const std::string &path, TTree &jets,
                                   JetBranch &jet_run, JetBranch &jet_event)
{
  std::vector<IndexedJet> index;
  const auto entries = jets.GetEntries();
  index.reserve(static_cast<std::size_t>(entries));
  for (Long64_t entry = 0; entry < entries; ++entry)
  {
    if (jet_run.source.GetEntry(entry) <= 0 || jet_event.source.GetEntry(entry) <= 0)
      throw std::runtime_error("Incomplete jet event ID read in " + path);
    const int r = jet_run.integer(), event = jet_event.integer();
    if (r < 0 || event < 0) continue;
    if (r != run) throw std::runtime_error("Unexpected jet run ID in " + path);
    index.push_back({event_key(r, event), entry});
  }
  const auto by_event = [](const IndexedJet &left, const IndexedJet &right)
  {
    return left.key < right.key;
  };
  if (!std::is_sorted(index.begin(), index.end(), by_event))
    std::sort(index.begin(), index.end(), by_event);
  return index;
}

bool scalar_int_leaf(TLeaf *leaf)
{
  return leaf && leaf->GetLenStatic() == 1 && !leaf->GetLeafCount() &&
         std::string_view(leaf->GetTypeName()) == "Int_t";
}

std::string snapshot(const std::array<std::string, 5> &paths)
{
  std::ostringstream out;
  for (const auto &path : paths)
    out << path << '\t' << fs::file_size(path) << '\t'
        << std::chrono::duration_cast<std::chrono::nanoseconds>(fs::last_write_time(path).time_since_epoch()).count() << '\n';
  return out.str();
}

bool current_output(const std::string &path, const std::string &inputs)
{
  if (!fs::is_regular_file(path)) return false;
  TFile file(path.c_str(), "READ");
  if (file.IsZombie() || file.TestBit(TFile::kRecovered)) return false;
  auto *version = file.Get<TParameter<int>>("matching_schema");
  auto *source = file.Get<TNamed>("input_snapshot");
  if (!version || version->GetVal() != matched_schema_version || !source || inputs != source->GetTitle()) return false;
  for (const char *channel : matched_tree_names)
    if (!file.Get<TTree>(channel)) return false;
  return true;
}

void build_run(int run, const std::array<std::string, 5> &paths, const std::string &destination)
{
  const auto inputs = snapshot(paths);
  if (current_output(destination, inputs))
  {
    Info("build_v0_jet_ntuple", "Run %d already matches the current inputs", run);
    return;
  }

  TFile jet_file(paths.back().c_str(), "READ");
  auto *jets = jet_file.Get<TTree>("jettree");
  if (!jets || jet_file.TestBit(TFile::kRecovered)) throw std::runtime_error("Cannot read jettree from " + paths.back());
  std::unordered_map<std::string, JetBranch *> by_name;
  std::vector<std::unique_ptr<JetBranch>> branches;
  for (auto *object : *jets->GetListOfBranches())
  {
    auto &branch = *static_cast<TBranch *>(object);
    branches.emplace_back(std::make_unique<JetBranch>(branch));
    by_name.emplace(branch.GetName(), branches.back().get());
  }
  const auto branch = [&](const std::string &name)
  {
    const auto found = by_name.find(name);
    if (found == by_name.end()) throw std::runtime_error("Missing jet branch " + name);
    return found->second;
  };
  auto *jet_run = branch("run_id"), *jet_event = branch("event_id");
  auto *trigger = branch("gl1_trigger_vector_scaled");
  std::array<RadiusJets, jet_radii.size()> radius_jets{};
  for (std::size_t r = 0; r < jet_radii.size(); ++r)
  {
    const std::string prefix = TString::Format("unsubjet%02d_", jet_radii[r]).Data();
    radius_jets[r] = {branch(prefix + "e"), branch(prefix + "pt_calib"),
                      branch(prefix + "eta"), branch(prefix + "phi"), {}};
  }
  const auto jet_index = index_jets(run, paths.back(), *jets, *jet_run, *jet_event);
  std::vector<bool> wrote_event(jet_index.size(), false);
  Long64_t n_matched_events = 0;

  StagedFile staged(destination);
  TreeSizeLimit size_limit;
  std::array<RadiusMatches, jet_radii.size()> matches;
  TFile output(staged.name.c_str(), "RECREATE");
  if (output.IsZombie()) throw std::runtime_error("Cannot write " + destination);
  // Keep buffers for only one KFP input tree and one output tree at a time.
  for (std::size_t c = 0; c < matched_tree_names.size(); ++c)
  {
    TFile candidate_file(paths[c].c_str(), "READ");
    auto *candidates = candidate_file.Get<TTree>("DecayTree");
    if (!candidates || candidate_file.TestBit(TFile::kRecovered))
      throw std::runtime_error("Cannot read DecayTree from " + paths[c]);
    const TString particle = c < 2 ? "K_S0" : "Lambda0";
    auto *eta = candidates->GetLeaf(particle + "_pseudorapidity");
    auto *phi = candidates->GetLeaf(particle + "_phi");
    auto *candidate_run = candidates->GetLeaf("runNumber");
    auto *candidate_event = candidates->GetLeaf("eventNumber");
    if (!eta || !phi || !scalar_int_leaf(candidate_run) || !scalar_int_leaf(candidate_event))
      throw std::runtime_error("Missing or incompatible KFP run, event or angular branches in " + paths[c]);

    output.cd();
    std::unique_ptr<TTree> joined(candidates->CloneTree(0));
    if (!joined) throw std::runtime_error("Could not clone KFP tree " + paths[c]);
    joined->SetName(matched_tree_names[c]);
    joined->SetTitle("KFP candidate with at least one eligible same-event jet");
    joined->SetAutoFlush(-16000000);
    for (const auto &item : branches) item->attach(*joined);
    for (std::size_t r = 0; r < jet_radii.size(); ++r) matches[r].attach(*joined, jet_radii[r]);

    const auto entries = candidates->GetEntries();
    int cached_event = -1;
    auto indexed = jet_index.cend();
    bool has_eligible_jet = false;
    for (Long64_t entry = 0; entry < entries; ++entry)
    {
      if (candidate_run->GetBranch()->GetEntry(entry) <= 0 || candidate_event->GetBranch()->GetEntry(entry) <= 0)
        throw std::runtime_error("Incomplete KFP ID read in " + paths[c]);
      const int r = static_cast<int>(candidate_run->GetValueLong64());
      const int event = static_cast<int>(candidate_event->GetValueLong64());
      if (r < 0 || event < 0) continue;
      if (r != run) throw std::runtime_error("Unexpected KFP run ID in " + paths[c]);

      if (event != cached_event)
      {
        cached_event = event;
        has_eligible_jet = false;
        const auto key = event_key(r, event);
        indexed = std::lower_bound(jet_index.cbegin(), jet_index.cend(), key,
                                   [](const IndexedJet &jet, std::uint64_t target) { return jet.key < target; });
        Long64_t selected_entry = -1;
        // Only inspect the trigger for events with at least one candidate.
        for (auto it = indexed; it != jet_index.cend() && it->key == key; ++it)
        {
          if (trigger->source.GetEntry(it->entry) <= 0)
            throw std::runtime_error("Incomplete jet trigger read in " + paths.back());
          if (!trigger->triggered()) continue;
          if (selected_entry >= 0) throw std::runtime_error("Duplicate triggered jet (run,event) " +
                                                           std::to_string(run) + "," + std::to_string(event));
          selected_entry = it->entry;
        }
        if (selected_entry < 0) continue;
        if (jets->GetEntry(selected_entry) <= 0) throw std::runtime_error("Incomplete jet read in " + paths.back());
        for (auto &radius : radius_jets)
        {
          radius.read();
          has_eligible_jet |= !radius.eligible.empty();
        }
      }
      if (!has_eligible_jet) continue;

      if (eta->GetBranch()->GetEntry(entry) <= 0 || phi->GetBranch()->GetEntry(entry) <= 0)
        throw std::runtime_error("Incomplete KFP angle read in " + paths[c]);
      const double candidate_eta = eta->GetValue(), candidate_phi = phi->GetValue();
      if (!std::isfinite(candidate_eta) || !std::isfinite(candidate_phi)) continue;
      if (candidates->GetEntry(entry) <= 0) throw std::runtime_error("Incomplete KFP entry read in " + paths[c]);
      for (std::size_t axis = 0; axis < jet_radii.size(); ++axis)
        matches[axis].fill(candidate_eta, candidate_phi, radius_jets[axis].eligible);
      if (joined->Fill() < 0) throw std::runtime_error("Cannot fill joined KFP tree");
      const auto offset = indexed - jet_index.cbegin();
      if (!wrote_event[offset])
      {
        wrote_event[offset] = true;
        ++n_matched_events;
      }
    }
    output.cd();
    TParameter<Long64_t>(Form("%s_input_rows", matched_tree_names[c]), entries).Write();
    if (joined->Write() <= 0) throw std::runtime_error("Cannot save KFP join");
  }

  output.cd();
  TParameter<int>("matching_schema", matched_schema_version).Write();
  TParameter<int>("run", run).Write();
  TParameter<Long64_t>("jet_events_matched", n_matched_events).Write();
  TNamed("input_snapshot", inputs.c_str()).Write();
  TNamed("jet_selection", jet_selection).Write();
  TNamed("jet_branch_prefix", "jet_").Write();
  output.Close();
  if (output.TestBit(TFile::kWriteError)) throw std::runtime_error("Cannot finalize " + destination);
  if (snapshot(paths) != inputs) throw std::runtime_error("An input changed while building run " + std::to_string(run));
  staged.publish(destination);
  Info("build_v0_jet_ntuple", "Run %d: %lld paired events written in %s", run, n_matched_events, destination.c_str());
}
}

void build_v0_jet_ntuple(const char *input = lambda_ks_jet::default_dataset,
                          const char *matching_dir = nullptr, const char *run_list = nullptr)
{
  using namespace lambda_ks_jet;
  const auto dataset = input_directory(input);
  const auto output = matched_file_pattern(dataset, matching_dir);
  const auto requested = read_run_list("build_v0_jet_ntuple", run_list, dataset);
  if (requested.empty()) return;
  const std::array<TString, 5> patterns = {
      file_pattern(dataset, candidate_channels[0]), file_pattern(dataset, candidate_channels[1]),
      file_pattern(dataset, candidate_channels[2]), file_pattern(dataset, candidate_channels[3]),
      file_pattern(dataset, "jet")};
  const auto runs = available_runs("build_v0_jet_ntuple",
      {patterns[0], patterns[1], patterns[2], patterns[3], patterns[4]}, requested);
  if (runs.empty()) return;
  try
  {
    fs::create_directories(gSystem->DirName(output.Data()));
    for (int run : runs)
    {
      std::array<std::string, 5> paths;
      for (std::size_t i = 0; i < paths.size(); ++i) paths[i] = file_for_run(patterns[i], run).Data();
      build_run(run, paths, file_for_run(output, run).Data());
    }
  }
  catch (const std::exception &error)
  {
    Error("build_v0_jet_ntuple", "%s", error.what());
  }
}
