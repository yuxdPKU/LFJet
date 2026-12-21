#include "match_io.h"

#include <TBranch.h>
#include <TDirectory.h>
#include <TFile.h>
#include <TLeaf.h>
#include <TNamed.h>
#include <TParameter.h>
#include <TTree.h>

#include <cmath>
#include <limits>
#include <stdexcept>
#include <type_traits>
#include <utility>

namespace lfmc
{
namespace
{
constexpr int run29 = 29;
constexpr int schema_version = vertex_schema;
using Key = std::pair<int, int>;
const Key no_key{-1, -1};

struct EventRow
{
  int run = run29;
  MatchEvent fields;
  unsigned n_matched_v0 = 0, n_reco_os = 0;
  std::vector<std::string> qa_names;
  std::vector<int> qa_counts;
  std::vector<std::string>* qa_names_address = &qa_names;
  std::vector<int>* qa_counts_address = &qa_counts;
};

struct DetailEvent
{
  int run = run29, segment = -1, event = -1;
  bool truth_ref = false, reco_ref = false;
  float truth_jet_pt = 0.f, truth_jet_eta = 0.f, truth_jet_phi = 0.f;
  float reco_jet_pt = 0.f, reco_jet_eta = 0.f, reco_jet_phi = 0.f;

  void from_event(const MatchEvent& data)
  {
    segment = data.segment;
    event = data.event;
    truth_ref = data.truth_ref;
    reco_ref = data.reco_ref;
    truth_jet_pt = data.truth_jet_pt;
    truth_jet_eta = data.truth_jet_eta;
    truth_jet_phi = data.truth_jet_phi;
    reco_jet_pt = data.reco_jet_pt;
    reco_jet_eta = data.reco_jet_eta;
    reco_jet_phi = data.reco_jet_phi;
  }
};

template<class T> constexpr char root_leaf_type()
{
  if constexpr (std::is_same_v<T, bool>) return 'O';
  if constexpr (std::is_same_v<T, int>) return 'I';
  if constexpr (std::is_same_v<T, unsigned>) return 'i';
  if constexpr (std::is_same_v<T, float>) return 'F';
  if constexpr (std::is_same_v<T, double>) return 'D';
}

class TreeBinding
{
 public:
  TreeBinding(TTree& tree, bool writing) : tree_(tree), writing_(writing) {}

  template<class T>
  void field(const char* name, T& value)
  {
    if constexpr (std::is_array_v<T>)
      primitive(name, value, std::extent_v<T>);
    else
      primitive(name, &value, 1);
  }

  template<class T>
  void vector(const char* name, std::vector<T>*& address)
  {
    if (writing_)
    {
      if (!tree_.Branch(name, address)) fail(name);
    }
    else
    {
      auto& branch = existing(name);
      if (tree_.SetBranchAddress(name, &address) != TTree::kMatch) fail(name);
      branch.SetAutoDelete(false);
    }
  }

 private:
  TTree& tree_;
  bool writing_;

  void fail(const char* name) const
  {
    throw std::runtime_error(std::string(tree_.GetName()) + ": unavailable or incompatible branch " + name);
  }

  TBranch& existing(const char* name)
  {
    auto* branch = tree_.GetBranch(name);
    if (!branch || branch->GetEntries() != tree_.GetEntries()) fail(name);
    return *branch;
  }

  template<class T>
  void primitive(const char* name, T* address, std::size_t count)
  {
    if (writing_)
    {
      std::string leaf = name;
      if (count > 1) leaf += "[" + std::to_string(count) + "]";
      leaf += '/';
      leaf += root_leaf_type<T>();
      if (!tree_.Branch(name, address, leaf.c_str())) fail(name);
    }
    else
    {
      auto* leaf = existing(name).GetLeaf(name);
      if (!leaf || leaf->GetLeafCount() || leaf->GetLenStatic() != static_cast<int>(count) ||
          tree_.SetBranchAddress(name, address) != TTree::kMatch)
        fail(name);
    }
  }
};

#define MATCH_FIELD(name) bind.field(#name, data.name)
void bind_detail(TreeBinding& bind, DetailEvent& data)
{
  MATCH_FIELD(run);
  MATCH_FIELD(segment);
  MATCH_FIELD(event);
  MATCH_FIELD(truth_ref);
  MATCH_FIELD(reco_ref);
  MATCH_FIELD(truth_jet_pt);
  MATCH_FIELD(truth_jet_eta);
  MATCH_FIELD(truth_jet_phi);
  MATCH_FIELD(reco_jet_pt);
  MATCH_FIELD(reco_jet_eta);
  MATCH_FIELD(reco_jet_phi);
}

void bind_event(TTree& tree, EventRow& row, bool writing)
{
  TreeBinding bind(tree, writing);
  auto& data = row.fields;
  bind.field("run", row.run);
  MATCH_FIELD(segment);
  MATCH_FIELD(event);
  MATCH_FIELD(lead_truth_pt);
  MATCH_FIELD(max_raw_pt);
  MATCH_FIELD(has_reco_jets);
  MATCH_FIELD(truth_ref);
  MATCH_FIELD(reco_ref);
  MATCH_FIELD(truth_jet_pt);
  MATCH_FIELD(truth_jet_eta);
  MATCH_FIELD(truth_jet_phi);
  MATCH_FIELD(reco_jet_pt);
  MATCH_FIELD(reco_jet_eta);
  MATCH_FIELD(reco_jet_phi);
  MATCH_FIELD(alternatives);
  bind.field("n_matched_v0", row.n_matched_v0);
  bind.field("n_reco_os", row.n_reco_os);
  bind.vector("qa_names", row.qa_names_address);
  bind.vector("qa_counts", row.qa_counts_address);
}

void bind_v0(TTree& tree, DetailEvent& event, MatchedV0& data, bool writing)
{
  TreeBinding bind(tree, writing);
  bind_detail(bind, event);
  MATCH_FIELD(truth_production_z);
  MATCH_FIELD(reco_pv_z);
  MATCH_FIELD(mother_id);
  MATCH_FIELD(pdg);
  MATCH_FIELD(primary_id);
  MATCH_FIELD(parent_id);
  MATCH_FIELD(parent_pdg);
  MATCH_FIELD(xi_origin);
  MATCH_FIELD(xi_root);
  MATCH_FIELD(covered);
  MATCH_FIELD(pair);
  MATCH_FIELD(silicon_pair);
  MATCH_FIELD(silicon_bc0);
  MATCH_FIELD(selected);
  MATCH_FIELD(px);
  MATCH_FIELD(py);
  MATCH_FIELD(pz);
  MATCH_FIELD(e);
  MATCH_FIELD(daughter_id);
  MATCH_FIELD(daughter_pdg);
  MATCH_FIELD(daughter_px);
  MATCH_FIELD(daughter_py);
  MATCH_FIELD(daughter_pz);
  MATCH_FIELD(daughter_e);
  MATCH_FIELD(reco_id);
  MATCH_FIELD(reco_pt);
  MATCH_FIELD(reco_eta);
  MATCH_FIELD(reco_phi);
  MATCH_FIELD(reco_mass);
  MATCH_FIELD(truth_region);
  MATCH_FIELD(reco_region);
  MATCH_FIELD(truth_dr);
  MATCH_FIELD(reco_dr);
}

void bind_os(TTree& tree, DetailEvent& event, MatchedOS& data, bool writing)
{
  TreeBinding bind(tree, writing);
  bind_detail(bind, event);
  MATCH_FIELD(pdg);
  MATCH_FIELD(id);
  MATCH_FIELD(selected);
  MATCH_FIELD(pt);
  MATCH_FIELD(eta);
  MATCH_FIELD(phi);
  MATCH_FIELD(mass);
  MATCH_FIELD(region);
  MATCH_FIELD(dr);
  MATCH_FIELD(reco_pv_z);
}
#undef MATCH_FIELD

std::unique_ptr<TFile> open_file(const std::string& path, const char* mode)
{
  std::unique_ptr<TFile> file(TFile::Open(path.c_str(), mode));
  if (!file || !file->IsOpen() || file->IsZombie() || file->TestBit(TFile::kRecovered))
    throw std::runtime_error("Cannot open matched ROOT file: " + path);
  return file;
}

TTree& read_tree(TFile& file, const char* name)
{
  TTree* tree = nullptr;
  file.GetObject(name, tree);
  if (!tree) throw std::runtime_error(std::string(file.GetName()) + ": missing tree " + name);
  tree->SetCacheSize(8 * 1024 * 1024);
  tree->AddBranchToCache("*", true);
  return *tree;
}

template<class T>
T& metadata(TFile& file, const char* name)
{
  T* object = nullptr;
  file.GetObject(name, object);
  if (!object) throw std::runtime_error(std::string(file.GetName()) + ": missing metadata " + name);
  return *object;
}

void verify_identity(const std::string& sample, const std::string& digest, double min_weight)
{
  if (sample.empty() || digest.empty() || !std::isfinite(min_weight))
    throw std::invalid_argument("Matched ROOT metadata requires sample, digest and a finite threshold");
}

void fill(TTree& tree)
{
  if (tree.Fill() < 0) throw std::runtime_error(std::string(tree.GetName()) + ": failed to fill entry");
}

void read_entry(TTree& tree, Long64_t index)
{
  if (tree.GetEntry(index) <= 0)
    throw std::runtime_error(std::string(tree.GetName()) + ": failed reading entry " + std::to_string(index));
}

bool same_float(float a, float b)
{
  return a == b || (std::isnan(a) && std::isnan(b));
}

void check_detail(const MatchEvent& parent, const DetailEvent& detail, const char* name)
{
  if (detail.run != run29 || detail.segment != parent.segment || detail.event != parent.event ||
      detail.truth_ref != parent.truth_ref || detail.reco_ref != parent.reco_ref ||
      !same_float(detail.truth_jet_pt, parent.truth_jet_pt) ||
      !same_float(detail.truth_jet_eta, parent.truth_jet_eta) ||
      !same_float(detail.truth_jet_phi, parent.truth_jet_phi) ||
      !same_float(detail.reco_jet_pt, parent.reco_jet_pt) ||
      !same_float(detail.reco_jet_eta, parent.reco_jet_eta) ||
      !same_float(detail.reco_jet_phi, parent.reco_jet_phi))
    throw std::runtime_error(std::string(name) + ": inconsistent detail event or reference jet");
}

template<class Row>
void read_details(TTree& tree, Long64_t& position, Long64_t total, unsigned count,
                  const MatchEvent& event, const DetailEvent& detail, const Row& row,
                  std::vector<Row>& output)
{
  if (total - position < count)
    throw std::runtime_error(std::string(tree.GetName()) + ": missing detail entries");
  output.clear();
  output.reserve(count);
  for (unsigned i = 0; i < count; ++i)
  {
    read_entry(tree, position++);
    check_detail(event, detail, tree.GetName());
    output.push_back(row);
  }
}
}

struct MatchWriter::Impl
{
  Impl(const std::string& path, const std::string& sample, const std::string& digest, double min_weight)
    : sample(sample), digest(digest), min_weight(min_weight)
  {
    verify_identity(sample, digest, min_weight);
    TDirectory::TContext directory;
    file = open_file(path, "CREATE");
    file->cd();
    events = new TTree("match_events", "Run 29 event keys, reference jets and QA");
    v0_tree = new TTree("matched_v0", "Run 29 truth V0 and reconstruction association");
    os_tree = new TTree("reco_os", "Run 29 opposite-sign reconstructed V0 candidates");
    events->SetDirectory(file.get());
    v0_tree->SetDirectory(file.get());
    os_tree->SetDirectory(file.get());
    bind_event(*events, event, true);
    bind_v0(*v0_tree, detail, v0, true);
    bind_os(*os_tree, detail, os, true);
  }

  std::string sample, digest;
  double min_weight;
  EventRow event;
  DetailEvent detail;
  MatchedV0 v0;
  MatchedOS os;
  Key previous = no_key;
  TTree* events = nullptr;
  TTree* v0_tree = nullptr;
  TTree* os_tree = nullptr;
  std::unique_ptr<TFile> file;
  bool finished = false;
};

MatchWriter::MatchWriter(const std::string& path, const std::string& sample, const std::string& digest,
                         double min_weight)
  : impl_(std::make_unique<Impl>(path, sample, digest, min_weight))
{
}

MatchWriter::~MatchWriter() = default;

void MatchWriter::write(const MatchEvent& event, const std::vector<MatchedV0>& v0, const std::vector<MatchedOS>& os)
{
  auto& data = *impl_;
  if (data.finished) throw std::logic_error("Cannot fill a finished matched ROOT file");
  const Key key{event.segment, event.event};
  if (event.segment < 0 || event.event < 0 || key <= data.previous)
    throw std::invalid_argument("Match events must have unique, increasing (segment,event) keys");
  if (v0.size() > std::numeric_limits<unsigned>::max() || os.size() > std::numeric_limits<unsigned>::max())
    throw std::overflow_error("Too many matched detail entries for one event");

  data.event.fields = event;
  data.event.n_matched_v0 = static_cast<unsigned>(v0.size());
  data.event.n_reco_os = static_cast<unsigned>(os.size());
  data.event.qa_names.clear();
  data.event.qa_counts.clear();
  for (const auto& [name, count] : event.qa)
  {
    data.event.qa_names.push_back(name);
    data.event.qa_counts.push_back(count);
  }
  data.detail.from_event(event);
  for (const auto& row : v0)
  {
    data.v0 = row;
    fill(*data.v0_tree);
  }
  for (const auto& row : os)
  {
    data.os = row;
    fill(*data.os_tree);
  }
  fill(*data.events);
  data.previous = key;
}

void MatchWriter::finish()
{
  auto& data = *impl_;
  if (data.finished) throw std::logic_error("Matched ROOT file already finished");
  TDirectory::TContext directory(data.file.get());
  TParameter<int> version("lfmc_match_version", schema_version);
  TNamed cuts("lfmc_match_selection",match_selection);
  TNamed sample("lfmc_match_sample", data.sample.c_str());
  TNamed digest("lfmc_match_digest", data.digest.c_str());
  TParameter<double> threshold("lfmc_match_min_weight", data.min_weight);
  if (cuts.Write() <= 0 || version.Write() <= 0 || sample.Write() <= 0 || digest.Write() <= 0 || threshold.Write() <= 0 ||
      data.file->Write("", TObject::kOverwrite) <= 0 || data.file->TestBit(TFile::kWriteError))
    throw std::runtime_error("Failed writing matched ROOT file " + std::string(data.file->GetName()));
  data.file->Close();
  if (data.file->TestBit(TFile::kWriteError))
    throw std::runtime_error("Failed closing matched ROOT file " + std::string(data.file->GetName()));
  data.finished = true;
}

void read_match(const std::string& path, const std::string& sample, const std::string& digest, double min_weight,
                const std::function<void(const MatchEvent&, const std::vector<MatchedV0>&,
                                         const std::vector<MatchedOS>&)>& consume)
{
  verify_identity(sample, digest, min_weight);
  TDirectory::TContext directory;
  EventRow event;
  DetailEvent v0_event, os_event;
  MatchedV0 v0_row;
  MatchedOS os_row;
  auto file = open_file(path, "READ");
  if (std::string(metadata<TNamed>(*file, "lfmc_match_selection").GetTitle()) != match_selection ||
      metadata<TParameter<int>>(*file, "lfmc_match_version").GetVal() != schema_version ||
      metadata<TNamed>(*file, "lfmc_match_sample").GetTitle() != sample ||
      metadata<TNamed>(*file, "lfmc_match_digest").GetTitle() != digest ||
      metadata<TParameter<double>>(*file, "lfmc_match_min_weight").GetVal() != min_weight)
    throw std::runtime_error("Matched ROOT metadata disagrees with requested input: " + path);

  auto& events = read_tree(*file, "match_events");
  auto& v0_tree = read_tree(*file, "matched_v0");
  auto& os_tree = read_tree(*file, "reco_os");
  bind_event(events, event, false);
  bind_v0(v0_tree, v0_event, v0_row, false);
  bind_os(os_tree, os_event, os_row, false);
  const Long64_t n_events = events.GetEntries(), n_v0 = v0_tree.GetEntries(), n_os = os_tree.GetEntries();
  Long64_t v0_position = 0, os_position = 0;
  Key previous = no_key;
  std::vector<MatchedV0> v0;
  std::vector<MatchedOS> os;
  for (Long64_t i = 0; i < n_events; ++i)
  {
    read_entry(events, i);
    auto& fields = event.fields;
    const Key key{fields.segment, fields.event};
    if (event.run != run29 || fields.segment < 0 || fields.event < 0 || key <= previous)
      throw std::runtime_error("match_events: invalid, duplicate or unordered event key");
    if (!event.qa_names_address || !event.qa_counts_address ||
        event.qa_names_address->size() != event.qa_counts_address->size())
      throw std::runtime_error("match_events: inconsistent QA vector sizes");
    fields.qa.clear();
    for (std::size_t j = 0; j < event.qa_names_address->size(); ++j)
    {
      if (!fields.qa.emplace(event.qa_names_address->at(j), event.qa_counts_address->at(j)).second)
        throw std::runtime_error("match_events: duplicate QA name");
    }
    read_details(v0_tree, v0_position, n_v0, event.n_matched_v0, fields, v0_event, v0_row, v0);
    read_details(os_tree, os_position, n_os, event.n_reco_os, fields, os_event, os_row, os);
    consume(fields, v0, os);
    previous = key;
  }
  if (v0_position != n_v0 || os_position != n_os)
    throw std::runtime_error("Matched ROOT contains unjoined detail rows: " + path);
}
}
