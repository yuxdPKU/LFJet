#include "reader.h"
#include "raw_input.h"
#include "../feed_down/origin.h"
#include "../include/v0_candidate_categories.h"

#include <TBranch.h>
#include <TDirectory.h>
#include <TFile.h>
#include <TLeaf.h>
#include <TNamed.h>
#include <TTree.h>
#include <TTreeReader.h>
#include <TTreeReaderValue.h>
#include <TTreeReaderArray.h>

#include <algorithm>
#include <cmath>
#include <filesystem>
#include <initializer_list>
#include <limits>
#include <memory>
#include <optional>
#include <stdexcept>
#include <tuple>

namespace lfmc
{
namespace
{
namespace fs = std::filesystem;
constexpr int run29 = 29;
constexpr unsigned unmatched_track = std::numeric_limits<unsigned>::max();
constexpr short invalid_bc = std::numeric_limits<short>::max();

fs::path find_root_file(const raw::Location& source, const std::string& channel, int segment, bool optional)
{
  const auto& dir = source.directory;
  const auto folder = dir / channel;
  if (source.flat)
  {
    // A published channel can hold thousands of siblings and inReconstruction/.
    const auto path = dir / raw::product_name(channel,segment);
    if (fs::is_symlink(fs::symlink_status(folder)))
      throw std::runtime_error("Channel is a symlink: " + folder.string());
    const auto status = fs::symlink_status(path);
    if (optional && !fs::exists(status)) return {};
    if (!fs::is_regular_file(status))
      throw std::runtime_error("Missing or nonregular segment product: " + path.string());
    return path;
  }
  fs::path result;
  if (fs::exists(folder))
  {
    for (const auto& entry : fs::directory_iterator(folder))
    {
      if (entry.path().extension() != ".root")
      {
        continue;
      }
      if (!entry.is_regular_file() || !result.empty())
      {
        throw std::runtime_error("Expected only one regular ROOT file in " + folder.string());
      }
      result = entry.path();
    }
  }
  if (result.empty())
  {
    if (optional)
    {
      return {};
    }
    throw std::runtime_error("Missing ROOT file in " + folder.string());
  }

  std::string segment_token = std::to_string(segment);
  if (segment_token.size() < 5)
  {
    segment_token.insert(0, 5 - segment_token.size(), '0');
  }
  const std::string prefix = "outputKFParticle_" + channel + "_00000029_" + segment_token + "_";
  const std::string stem = result.stem().string();
  if (stem.compare(0, prefix.size(), prefix) != 0 || stem.size() == prefix.size() ||
      stem.find_first_not_of("0123456789", prefix.size()) != std::string::npos)
  {
    throw std::runtime_error("Unexpected run or segment filename: " + result.string());
  }
  return result;
}

std::unique_ptr<TFile> open_root(const fs::path& path)
{
  std::unique_ptr<TFile> file(TFile::Open(path.c_str(), "READ"));
  if (!file || file->IsZombie() || file->TestBit(TFile::kRecovered))
  {
    throw std::runtime_error("Cannot read intact ROOT file: " + path.string());
  }
  return file;
}

TTree& find_tree(TFile& file, const char* name)
{
  TTree* tree = nullptr;
  file.GetObject(name, tree);
  if (!tree)
  {
    throw std::runtime_error(std::string("Missing tree ") + name + " in " + file.GetName());
  }
  return *tree;
}

void require_branch(TTree& tree, const std::string& name)
{
  const auto* field = tree.GetBranch(name.c_str());
  if (!field || field->GetEntries() != tree.GetEntries())
  {
    throw std::runtime_error(std::string(tree.GetName()) + ": missing or truncated branch " + name);
  }
}

template<class T>
TTreeReaderValue<T> branch(TTreeReader& reader, const std::string& name)
{
  require_branch(*reader.GetTree(), name);
  return TTreeReaderValue<T>(reader, name.c_str());
}

template<class T>
const T& value(TTreeReaderValue<T>& field)
{
  const auto* data = field.Get();
  if (!data || field.GetSetupStatus() < 0)
  {
    throw std::runtime_error(std::string("Cannot read branch ") + field.GetBranchName());
  }
  return *data;
}

struct EntryRange
{
  Long64_t first, count;
};

// Leave ROOT's range unset for zero entries. In particular, [0,0) cannot
// represent an empty slice in ROOT because its upper bound is treated as unset.
class SegmentTreeReader
{
 public:
  SegmentTreeReader(TTree& tree, const std::optional<EntryRange>& range)
    : reader(&tree), m_range(range), m_expected(range ? range->count : tree.GetEntries())
  {
  }

  bool next()
  {
    if (m_expected == 0)
    {
      return false;
    }
    if (m_range)
    {
      const auto range = *m_range;
      m_range.reset();
      if (reader.SetEntriesRange(range.first, range.first + range.count) != TTreeReader::kEntryValid)
      {
        throw std::runtime_error(std::string("Cannot set entry range of tree ") + reader.GetTree()->GetName());
      }
    }
    if (!reader.Next())
    {
      return false;
    }
    ++m_read;
    return true;
  }

  void check_complete() const
  {
    if (m_read != m_expected ||
        (m_expected != 0 && reader.GetEntryStatus() != TTreeReader::kEntryBeyondEnd))
    {
      throw std::runtime_error(std::string("Incomplete read of tree ") + reader.GetTree()->GetName());
    }
  }

  TTreeReader reader;

 private:
  std::optional<EntryRange> m_range;
  Long64_t m_expected;
  Long64_t m_read = 0;
};

void check_scope(int run, int segment, int expected_segment, const char* tree)
{
  if (run != run29 || segment != expected_segment)
  {
    throw std::runtime_error(std::string(tree) + ": unexpected run or segment");
  }
}

Event& listed_event(std::map<int, Event>& events, int event, const char* tree)
{
  const auto found = events.find(event);
  if (found == events.end())
  {
    throw std::runtime_error(std::string(tree) + ": event " + std::to_string(event) + " absent from truth_jet");
  }
  return found->second;
}

std::vector<JetInput> read_jets(const std::vector<float>& e, const std::vector<float>& pt,
                                const std::vector<float>& eta, const std::vector<float>& phi,
                                const std::vector<float>& raw_pt)
{
  if (pt.size() != e.size() || eta.size() != e.size() || phi.size() != e.size() ||
      raw_pt.size() != e.size())
  {
    throw std::runtime_error("Jet four-vector branches have different sizes");
  }
  std::vector<JetInput> jets;
  jets.reserve(e.size());
  for (std::size_t i = 0; i < e.size(); ++i)
  {
    jets.push_back({e[i], pt[i], eta[i], phi[i], raw_pt[i]});
  }
  return jets;
}

void read_truth_jets(TTree& tree, std::map<int, Event>& events, int segment, int expected_events,
                     const std::optional<EntryRange>& range = std::nullopt)
{
  const auto entries = range ? range->count : tree.GetEntries();
  if (expected_events >= 0 && entries != expected_events)
  {
    throw std::runtime_error("Unexpected truth_jet event count: " + std::to_string(entries));
  }
  SegmentTreeReader scope(tree, range);
  auto& reader = scope.reader;
  auto run = branch<Int_t>(reader, "run");
  auto seg = branch<Int_t>(reader, "segment");
  auto event = branch<Int_t>(reader, "event");
  auto present = branch<Bool_t>(reader, "truth_jet_r04_present");
  auto e = branch<std::vector<float>>(reader, "truth_jet_r04_e");
  auto pt = branch<std::vector<float>>(reader, "truth_jet_r04_pt");
  auto eta = branch<std::vector<float>>(reader, "truth_jet_r04_eta");
  auto phi = branch<std::vector<float>>(reader, "truth_jet_r04_phi");
  while (scope.next())
  {
    check_scope(value(run), value(seg), segment, tree.GetName());
    const int event_number = value(event);
    auto [it, inserted] = events.try_emplace(event_number);
    if (!inserted)
    {
      throw std::runtime_error("Duplicate truth_jet event: " + std::to_string(event_number));
    }
    if (!value(present))
    {
      throw std::runtime_error("Missing truth radius-04 jet container for event " + std::to_string(event_number));
    }
    it->second.event = event_number;
    it->second.truth_jets = read_jets(value(e), value(pt), value(eta), value(phi), value(pt));
  }
  scope.check_complete();
}

using ParticleIdentity = std::tuple<int, int, int>;  // embedding, barcode, signed PDG
using ParticleIndex = std::map<int, std::map<ParticleIdentity, unsigned>>;

ParticleIndex read_hepmc(TTree& tree, std::map<int, Event>& events, int segment,
                         const std::optional<EntryRange>& range = std::nullopt)
{
  SegmentTreeReader scope(tree, range);
  auto& reader = scope.reader;
  auto run = branch<Int_t>(reader, "run");
  auto seg = branch<Int_t>(reader, "segment");
  auto event = branch<Int_t>(reader, "event");
  auto embedding = branch<Int_t>(reader, "embedding_id");
  auto barcode = branch<Int_t>(reader, "barcode");
  auto pdg = branch<Int_t>(reader, "pdg");
  ParticleIndex particles;
  while (scope.next())
  {
    check_scope(value(run), value(seg), segment, tree.GetName());
    const int event_number = value(event);
    auto& current = listed_event(events, event_number, tree.GetName());
    ++current.truth_qa["HepMC_" + species(value(pdg))];
    if (value(barcode) > 0)
    {
      ++particles[event_number][{value(embedding), value(barcode), value(pdg)}];
    }
  }
  scope.check_complete();
  return particles;
}

void read_decay_finder(TTree& tree, std::map<int, Event>& events, int segment,
                       const std::optional<EntryRange>& range = std::nullopt)
{
  SegmentTreeReader scope(tree, range);
  auto& reader = scope.reader;
  auto run = branch<Int_t>(reader, "run");
  auto seg = branch<Int_t>(reader, "segment");
  auto event = branch<Int_t>(reader, "event");
  auto decay = branch<std::vector<int>>(reader, "decay_pdgs");
  while (scope.next())
  {
    check_scope(value(run), value(seg), segment, tree.GetName());
    auto& current = listed_event(events, value(event), tree.GetName());
    const auto& pdgs = value(decay);
    if (pdgs.empty())
    {
      throw std::runtime_error("DecayFinder row has no mother PDG");
    }
    ++current.truth_qa["DecayFinder_" + species(pdgs.front())];
  }
  scope.check_complete();
}

void read_mothers(TTree& tree, std::map<int, Event>& events, int segment, const ParticleIndex& hepmc,
                  const std::optional<EntryRange>& range = std::nullopt)
{
  SegmentTreeReader scope(tree, range);
  auto& reader = scope.reader;
  auto run = branch<Int_t>(reader, "run");
  auto seg = branch<Int_t>(reader, "segment");
  auto event = branch<Int_t>(reader, "event");
  auto id = branch<Int_t>(reader, "g4_mother_id");
  auto pdg = branch<Int_t>(reader, "g4_mother_pdg");
  auto parent_id = branch<Int_t>(reader, "g4_parent_id");
  auto parent_pdg = branch<Int_t>(reader, "g4_parent_pdg");
  auto primary_id = branch<Int_t>(reader, "g4_primary_id");
  auto is_primary = branch<Bool_t>(reader, "g4_is_primary");
  auto embedding = branch<Int_t>(reader, "g4_embedding_id");
  auto embedding_known = branch<Bool_t>(reader, "g4_embedding_known");
  auto barcode = branch<Int_t>(reader, "g4_mother_barcode");
  auto xi = branch<Int_t>(reader, "xi_origin");
  auto ancestors = branch<std::vector<int>>(reader, "g4_parent_chain_ids");
  auto ancestor_pdgs = branch<std::vector<int>>(reader, "g4_parent_chain_pdgs");
  auto px = branch<Double_t>(reader, "g4_mother_px");
  auto py = branch<Double_t>(reader, "g4_mother_py");
  auto pz = branch<Double_t>(reader, "g4_mother_pz");
  auto e = branch<Double_t>(reader, "g4_mother_e");
  require_branch(tree, "g4_production_vertex_xyz");
  TTreeReaderArray<Double_t> xyz(reader, "g4_production_vertex_xyz");
  auto target = branch<Bool_t>(reader, "g4_target_decay");
  auto daughter_ids = branch<std::vector<int>>(reader, "g4_daughter_ids");
  auto daughter_pdgs = branch<std::vector<int>>(reader, "g4_daughter_pdgs");
  auto daughter_px = branch<std::vector<float>>(reader, "g4_daughter_px");
  auto daughter_py = branch<std::vector<float>>(reader, "g4_daughter_py");
  auto daughter_pz = branch<std::vector<float>>(reader, "g4_daughter_pz");
  auto daughter_e = branch<std::vector<float>>(reader, "g4_daughter_e");
  ParticleIndex primaries;
  while (scope.next())
  {
    check_scope(value(run), value(seg), segment, tree.GetName());
    const int event_number = value(event);
    auto& current = listed_event(events, event_number, tree.GetName());
    auto& mothers = current.mothers;
    if (!value(target))
    {
      throw std::runtime_error("truth_v0 contains a row outside the required target decay channels");
    }
    if (value(daughter_ids).size() != 2 || value(daughter_pdgs).size() != 2 ||
        value(daughter_px).size() != 2 || value(daughter_py).size() != 2 ||
        value(daughter_pz).size() != 2 || value(daughter_e).size() != 2)
    {
      throw std::runtime_error("truth_v0 daughter branches must contain exactly two values");
    }
    if (value(ancestors).size() != value(ancestor_pdgs).size())
    {
      throw std::runtime_error("truth_v0 ancestor ID and PDG branches have different sizes");
    }
    const int mother_id = value(id);
    if (value(daughter_ids)[0] == value(daughter_ids)[1] ||
        std::any_of(mothers.begin(), mothers.end(), [mother_id](const Mother& m) { return m.id == mother_id; }))
    {
      throw std::runtime_error("Duplicate mother or daughter identity in truth_v0");
    }
    Mother mother{mother_id, value(pdg), value(parent_id), value(parent_pdg), value(primary_id), value(xi),
                  value(px), value(py), value(pz), value(e), {}};
    if (xyz.GetSize()!=3) throw std::runtime_error("Invalid G4 mother production vertex");
    mother.production_z = xyz[2];
    for (unsigned i = 0; i < 2; ++i)
    {
      mother.d[i] = {value(daughter_ids)[i], value(daughter_pdgs)[i],
                     value(daughter_px)[i], value(daughter_py)[i], value(daughter_pz)[i], value(daughter_e)[i]};
    }
    if (mother.primary_id > 0)
    {
      int root_pdg = mother.parent_id == mother.primary_id ? mother.parent_pdg : 0;
      for (std::size_t i = 0; i < value(ancestors).size(); ++i)
      {
        if (value(ancestors)[i] == mother.primary_id)
        {
          root_pdg = value(ancestor_pdgs)[i];
          break;
        }
      }
      mother.xi_root = root_pdg == 3312 || root_pdg == -3312 || root_pdg == 3322 || root_pdg == -3322;
    }
    if (value(is_primary))
    {
      ++current.truth_qa["G4_primary_" + species(mother.pdg)];
      if (value(embedding_known) && value(barcode) > 0)
      {
        ++primaries[event_number][{value(embedding), value(barcode), mother.pdg}];
      }
    }
    mothers.push_back(mother);
  }
  scope.check_complete();

  for (const auto& [event_number, g4] : primaries)
  {
    const auto generator = hepmc.find(event_number);
    if (generator == hepmc.end())
    {
      continue;
    }
    auto& qa = events.at(event_number).truth_qa;
    for (const auto& [identity, count] : g4)
    {
      const auto found = generator->second.find(identity);
      if (count == 1 && found != generator->second.end() && found->second == 1)
      {
        ++qa["HepMC_linked_" + species(std::get<2>(identity))];
      }
    }
  }
}

void read_links(TTree& tree, std::map<int, Event>& events, int segment,
                const std::optional<EntryRange>& range = std::nullopt)
{
  SegmentTreeReader scope(tree, range);
  auto& reader = scope.reader;
  auto run = branch<Int_t>(reader, "run");
  auto seg = branch<Int_t>(reader, "segment");
  auto event = branch<Int_t>(reader, "event");
  auto truth = branch<Int_t>(reader, "truth_track_id");
  auto reco = branch<UInt_t>(reader, "reco_track_id");
  auto weight = branch<Float_t>(reader, "match_weight");
  auto matched = branch<Bool_t>(reader, "has_reco_match");
  auto crossing = branch<Short_t>(reader, "bunch_crossing");
  auto valid_bc = branch<Bool_t>(reader, "bunch_crossing_valid");
  auto mvtx = branch<UInt_t>(reader, "nMVTX");
  auto intt = branch<UInt_t>(reader, "nINTT");
  while (scope.next())
  {
    check_scope(value(run), value(seg), segment, tree.GetName());
    auto& source = listed_event(events, value(event), tree.GetName());
    const int daughter = value(truth);
    if (std::none_of(source.mothers.begin(), source.mothers.end(),
                    [daughter](const Mother& m) { return m.d[0].id == daughter || m.d[1].id == daughter; }))
    {
      throw std::runtime_error("TrackTruthMatches references an unknown truth daughter");
    }
    auto [entry, inserted] = source.links.try_emplace(daughter);
    auto& links = entry->second;
    if (!value(matched))
    {
      if (!inserted || value(reco) != unmatched_track || value(weight) != 0 ||
          value(crossing) != invalid_bc || value(valid_bc) || value(mvtx) || value(intt))
      {
        throw std::runtime_error("Invalid or duplicate explicit unmatched daughter row");
      }
      continue;
    }
    const unsigned reco_track = value(reco);
    const float match_weight = value(weight);
    if ((!inserted && links.empty()) || reco_track == unmatched_track ||
        !std::isfinite(match_weight) || match_weight < 0 ||
        std::any_of(links.begin(), links.end(), [reco_track](const Link& link) { return link.id == reco_track; }))
    {
      throw std::runtime_error("Invalid or duplicate positive truth-reco link");
    }
    links.push_back({reco_track, match_weight, value(valid_bc) && value(crossing) == 0,
                     value(mvtx) >= 1 && value(intt) >= 1});
  }
  scope.check_complete();
}

void read_reco_jets(TTree& tree, std::map<int, Event>& events, int segment,
                    const std::optional<EntryRange>& range = std::nullopt)
{
  SegmentTreeReader scope(tree, range);
  auto& reader = scope.reader;
  auto run = branch<Int_t>(reader, "run_id");
  auto event = branch<Int_t>(reader, "event_id");
  auto e = branch<std::vector<float>>(reader, "unsubjet04_e");
  auto pt = branch<std::vector<float>>(reader, "unsubjet04_pt_calib");
  auto eta = branch<std::vector<float>>(reader, "unsubjet04_eta");
  auto phi = branch<std::vector<float>>(reader, "unsubjet04_phi");
  auto raw_pt = branch<std::vector<float>>(reader, "unsubjet04_pt");
  std::optional<TTreeReaderValue<Int_t>> seg;
  if (range)
  {
    require_branch(tree, "segment");
    seg.emplace(reader, "segment");
  }
  while (scope.next())
  {
    check_scope(value(run), seg ? value(*seg) : segment, segment, tree.GetName());
    auto& source = listed_event(events, value(event), tree.GetName());
    if (source.has_reco_jets)
    {
      throw std::runtime_error("Duplicate jettree event: " + std::to_string(value(event)));
    }
    source.has_reco_jets = true;
    source.reco_jets = read_jets(value(e), value(pt), value(eta), value(phi), value(raw_pt));
  }
  scope.check_complete();
}

void read_candidates(TTree& tree, std::map<int, Event>& events, int segment, bool kshort,
                     const std::optional<EntryRange>& range = std::nullopt)
{
  SegmentTreeReader scope(tree, range);
  auto& reader = scope.reader;
  const std::string mother = kshort ? "K_S0_" : "Lambda0_";
  auto run = branch<Int_t>(reader, "runNumber");
  auto event = branch<Int_t>(reader, "eventNumber");
  auto pdg = branch<Int_t>(reader, mother + "PDG_ID");
  auto id1 = branch<Int_t>(reader, "track_1_track_ID");
  auto id2 = branch<Int_t>(reader, "track_2_track_ID");
  auto pdg1 = branch<Int_t>(reader, "track_1_PDG_ID");
  auto pdg2 = branch<Int_t>(reader, "track_2_PDG_ID");
  auto bc1 = branch<Int_t>(reader, "track_1_bunch_crossing");
  auto bc2 = branch<Int_t>(reader, "track_2_bunch_crossing");
  auto mvtx1 = branch<UInt_t>(reader, "track_1_MVTX_nHits");
  auto mvtx2 = branch<UInt_t>(reader, "track_2_MVTX_nHits");
  auto intt1 = branch<UInt_t>(reader, "track_1_INTT_nHits");
  auto intt2 = branch<UInt_t>(reader, "track_2_INTT_nHits");
  auto pt = branch<Float_t>(reader, mother + "pT");
  auto eta = branch<Float_t>(reader, mother + "pseudorapidity");
  auto phi = branch<Float_t>(reader, mother + "phi");
  auto mass = branch<Float_t>(reader, mother + "mass");
  auto primary_z = branch<Float_t>(reader, "primary_vertex_z");
  std::optional<TTreeReaderValue<Int_t>> seg;
  if (range)
  {
    require_branch(tree, "segment");
    seg.emplace(reader, "segment");
  }
  while (scope.next())
  {
    check_scope(value(run), seg ? value(*seg) : segment, segment, tree.GetName());
    auto& source = listed_event(events, value(event), tree.GetName());
    const int mother_pdg = value(pdg);
    if ((kshort && mother_pdg != 310) || value(id1) < 0 || value(id2) < 0 || value(id1) == value(id2))
    {
      throw std::runtime_error("Invalid candidate species or track IDs in " + mother + " ntuple");
    }
    const int pdg_first = value(pdg1);
    const int pdg_second = value(pdg2);
    int candidate_pdg = mother_pdg;
    if (!kshort)
    {
      const auto sign = lambda_ks_jet::identify_species(pdg_first, pdg_second);
      if (sign == lambda_ks_jet::Combined)
      {
        throw std::runtime_error("Lambda candidate does not have a unique proton prong");
      }
      candidate_pdg = sign == lambda_ks_jet::Lambda ? 3122 : -3122;
      if (mother_pdg != candidate_pdg)
      {
        ++source.truth_qa["KFP_Lambda_mother_sign_disagreement"];
      }
    }
    source.candidates.push_back({
        candidate_pdg, {static_cast<unsigned>(value(id1)), static_cast<unsigned>(value(id2))},
        {pdg_first, pdg_second}, value(bc1) == 0 && value(bc2) == 0,
        value(mvtx1) >= 1 && value(intt1) >= 1 && value(mvtx2) >= 1 && value(intt2) >= 1,
        value(pt), value(eta), value(phi), value(mass), value(primary_z)});
  }
  scope.check_complete();
}

struct IndexedTree
{
  TTree* tree = nullptr;
  std::vector<EntryRange> ranges;
};

struct IndexedChannel
{
  std::unique_ptr<TFile> file;
  std::vector<int> events;
  std::vector<int> ids;
  std::map<std::string, IndexedTree> trees;
};

struct RangeFields
{
  RangeFields(TTreeReader& reader, const std::string& name, IndexedTree& tree)
    : first(branch<Long64_t>(reader, "first_" + name))
    , count(branch<Long64_t>(reader, "count_" + name))
    , target(tree)
    , available(tree.tree ? tree.tree->GetEntries() : 0)
  {
  }

  TTreeReaderValue<Long64_t> first, count;
  IndexedTree& target;
  Long64_t available;
  Long64_t next = 0;
};

IndexedChannel open_indexed_channel(const fs::path& path, const std::string& sample, const std::string& digest,
                                    std::initializer_list<const char*> trees, bool optional_trees = false)
{
  TDirectory::TContext restore;
  IndexedChannel channel;
  channel.file = open_root(path);
  const auto* stored_sample = channel.file->Get<TNamed>("LFJetSample");
  const auto* stored_digest = channel.file->Get<TNamed>("LFJetCode");
  if (!stored_sample || !stored_digest || stored_sample->GetTitle() != sample || stored_digest->GetTitle() != digest)
  {
    throw std::runtime_error("Unexpected merged ROOT provenance in " + path.string());
  }

  auto& index = find_tree(*channel.file, "LFJetSegments");
  if (index.GetEntries() <= 0 || index.GetEntries() > std::numeric_limits<int>::max())
  {
    throw std::runtime_error("Invalid LFJetSegments size in " + path.string());
  }
  const auto size = static_cast<std::size_t>(index.GetEntries());
  channel.events.reserve(size);
  channel.ids.reserve(size);
  SegmentTreeReader scope(index, std::nullopt);
  auto& reader = scope.reader;
  auto seg = branch<Int_t>(reader, "segment");
  auto exposure = branch<Int_t>(reader, "events");
  std::vector<std::unique_ptr<RangeFields>> fields;
  for (const auto* name : trees)
  {
    auto& indexed = channel.trees[name];
    channel.file->GetObject(name, indexed.tree);
    if (!indexed.tree)
    {
      if (!optional_trees || channel.file->GetKey(name))
      {
        throw std::runtime_error(std::string("Missing or invalid merged tree ") + name + " in " + path.string());
      }
    }
    else
    {
      require_branch(*indexed.tree, "segment");
      const auto* leaf = indexed.tree->GetLeaf("segment");
      if (!leaf || std::string(leaf->GetTypeName()) != "Int_t" || leaf->GetLenStatic() != 1 || leaf->GetLeafCount())
      {
        throw std::runtime_error(std::string("Invalid segment branch in ") + name + " in " + path.string());
      }
    }
    indexed.ranges.reserve(size);
    fields.push_back(std::make_unique<RangeFields>(reader, name, indexed));
  }

  while (scope.next())
  {
    const int id = value(seg);
    if (id < 0 || (!channel.ids.empty() && id <= channel.ids.back()) || value(exposure) <= 0)
    {
      throw std::runtime_error("Invalid segment sequence or event count in " + path.string());
    }
    channel.ids.push_back(id);
    channel.events.push_back(value(exposure));
    for (auto& field : fields)
    {
      const Long64_t first = value(field->first);
      const Long64_t count = value(field->count);
      if (first != field->next || first > field->available || count < 0 || count > field->available - first)
      {
        throw std::runtime_error("Invalid merged entry range at segment " + std::to_string(value(seg)) +
                                 " in " + field->first.GetBranchName() + " of " + path.string());
      }
      field->target.ranges.push_back({first, count});
      field->next = first + count;
    }
  }
  scope.check_complete();
  for (const auto& field : fields)
  {
    if (field->next != field->available)
    {
      throw std::runtime_error(std::string("Incomplete merged tree coverage for ") + field->first.GetBranchName() +
                               " in " + path.string());
    }
  }
  return channel;
}
}  // namespace

struct MergedReader::Impl
{
  Impl(const fs::path& dir, const std::string& sample, const std::string& digest)
    : truth(open_indexed_channel(dir / "all_mctruth_29.root", sample, digest,
                                  {"truth_jet", "truth_v0", "hepmc_v0", "decay_finder"}))
    , links(open_indexed_channel(dir / "all_mc_track_match_29.root", sample, digest, {"TrackTruthMatches"}))
    , jets(open_indexed_channel(dir / "all_jet_reco_29.root", sample, digest, {"jettree"}))
    , kshort(open_indexed_channel(dir / "all_pipi_reco_29.root", sample, digest, {"DecayTree"}, true))
    , lambda(open_indexed_channel(dir / "all_ppi_reco_29.root", sample, digest, {"DecayTree"}, true))
  {
    for (const auto* channel : {&links, &jets, &kshort, &lambda})
    {
      if (channel->events != truth.events || channel->ids != truth.ids)
      {
        throw std::runtime_error(std::string("LFJetSegments IDs or exposures differ across channels in ") + channel->file->GetName());
      }
    }
    const auto& rows = truth.trees.at("truth_jet").ranges;
    for (std::size_t index = 0; index < rows.size(); ++index)
    {
      if (rows[index].count != truth.events[index])
      {
        throw std::runtime_error("Merged truth_jet event count disagrees with LFJetSegments at segment " +
                                 std::to_string(truth.ids[index]));
      }
    }
  }

  IndexedChannel truth, links, jets, kshort, lambda;
};

MergedReader::MergedReader(const std::string& merge_dir, const std::string& sample, const std::string& digest)
{
  if (sample.empty() || digest.empty() || !fs::is_directory(merge_dir))
  {
    throw std::runtime_error("Invalid directory, sample or digest for merged MC: " + merge_dir);
  }
  m_impl = std::make_unique<Impl>(merge_dir, sample, digest);
}

MergedReader::~MergedReader() = default;

int MergedReader::segments() const
{
  return static_cast<int>(segment_ids().size());
}

const std::vector<int>& MergedReader::segment_ids() const
{
  return m_impl->truth.ids;
}

std::map<int, Event> MergedReader::read(int segment, int expected_events)
{
  const auto& ids = segment_ids();
  const auto found = std::lower_bound(ids.begin(), ids.end(), segment);
  if (found == ids.end() || *found != segment)
  {
    throw std::runtime_error("Missing merged MC segment " + std::to_string(segment));
  }
  const auto index = static_cast<std::size_t>(found - ids.begin());
  const int exposure = m_impl->truth.events[index];
  if (expected_events >= 0 && expected_events != exposure)
  {
    throw std::runtime_error("Unexpected merged MC event count at segment " + std::to_string(segment));
  }

  std::map<int, Event> events;
  const auto& truth = m_impl->truth.trees.at("truth_jet");
  const auto& hepmc = m_impl->truth.trees.at("hepmc_v0");
  const auto& decay = m_impl->truth.trees.at("decay_finder");
  const auto& mothers = m_impl->truth.trees.at("truth_v0");
  const auto& links = m_impl->links.trees.at("TrackTruthMatches");
  const auto& jets = m_impl->jets.trees.at("jettree");
  const auto& kshort = m_impl->kshort.trees.at("DecayTree");
  const auto& lambda = m_impl->lambda.trees.at("DecayTree");
  read_truth_jets(*truth.tree, events, segment, exposure, truth.ranges[index]);
  const auto particles = read_hepmc(*hepmc.tree, events, segment, hepmc.ranges[index]);
  read_decay_finder(*decay.tree, events, segment, decay.ranges[index]);
  read_mothers(*mothers.tree, events, segment, particles, mothers.ranges[index]);
  read_links(*links.tree, events, segment, links.ranges[index]);
  read_reco_jets(*jets.tree, events, segment, jets.ranges[index]);
  if (kshort.tree)
  {
    read_candidates(*kshort.tree, events, segment, true, kshort.ranges[index]);
  }
  if (lambda.tree)
  {
    read_candidates(*lambda.tree, events, segment, false, lambda.ranges[index]);
  }
  return events;
}

std::map<int, Event> read_segment(const std::string& dir, int segment, int expected_events)
{
  const auto source = raw::from_path(dir,segment);
  if (!fs::is_directory(source.directory))
  {
    throw std::runtime_error("Invalid MC segment directory or segment number: " + dir);
  }
  std::map<int, Event> events;
  {
    auto file = open_root(find_root_file(source, "mctruth", segment, false));
    read_truth_jets(find_tree(*file, "truth_jet"), events, segment, expected_events);
    const auto hepmc = read_hepmc(find_tree(*file, "hepmc_v0"), events, segment);
    read_decay_finder(find_tree(*file, "decay_finder"), events, segment);
    read_mothers(find_tree(*file, "truth_v0"), events, segment, hepmc);
  }
  {
    auto file = open_root(find_root_file(source, "mc_track_match", segment, false));
    read_links(find_tree(*file, "TrackTruthMatches"), events, segment);
  }
  {
    auto file = open_root(find_root_file(source, "jet_reco", segment, false));
    read_reco_jets(find_tree(*file, "jettree"), events, segment);
  }
  for (const std::string channel : {"pipi_reco", "ppi_reco"})
  {
    const auto path = find_root_file(source, channel, segment, true);
    if (!path.empty())
    {
      auto file = open_root(path);
      read_candidates(find_tree(*file, "DecayTree"), events, segment, channel == "pipi_reco");
    }
  }
  return events;
}
}  // namespace lfmc
