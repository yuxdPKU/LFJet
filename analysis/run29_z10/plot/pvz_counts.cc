#include "../mc/exposure.h"
// Build with c++ -O2 and root-config --cflags --libs.
// Usage: pvz_counts MC_ROOT_DIR SNAPSHOT OUT_DIR RUN29_TSV [MATCH_TAG]
#include "../mc/analysis.h"

#include <TBranch.h>
#include <TDirectory.h>
#include <TFile.h>
#include <TNamed.h>
#include <TParameter.h>
#include <TTree.h>
#include <TTreeReader.h>
#include <TTreeReaderArray.h>
#include <TTreeReaderValue.h>
#include <TUUID.h>

#include <algorithm>
#include <array>
#include <cmath>
#include <filesystem>
#include <fstream>
#include <iomanip>
#include <iostream>
#include <limits>
#include <map>
#include <memory>
#include <optional>
#include <regex>
#include <set>
#include <sstream>
#include <stdexcept>
#include <string>
#include <tuple>
#include <utility>
#include <vector>

namespace
{
namespace fs = std::filesystem;
using lfmc::MatchedV0;
constexpr int segment_events = 1000;
constexpr double z_width = 2.0, daughter_pt_min = 0.0;
constexpr std::array<double, 10> jet_edges{0, 5, 10, 15, 20, 25, 30, 40, 60, 100};
const std::array<std::string, 3> species_names{"Kshort", "Lambda", "LambdaBar"};
const std::array<std::string, 4> cones{"JC", "PC+", "PC-", "PC"};
using PVKey = std::tuple<std::string, std::string, std::string, int, int>; // species, region, jet, z, V0 pT
using PTKey = std::tuple<std::string, std::string, std::string, int>;
using EtaKey = std::tuple<PTKey, std::string>;
using JointKey = std::tuple<std::string, std::string, int, int, std::string, int, int,
                            std::string, std::string, std::string, std::string>;

struct Config
{
  double sigma, low, high;
};

void require(bool ok, const std::string &message)
{
  if (!ok) throw std::runtime_error(message);
}

std::unique_ptr<TFile> open_file(const fs::path &path)
{
  std::unique_ptr<TFile> file(TFile::Open(path.c_str(), "READ"));
  require(file && !file->IsZombie() && !file->TestBit(TFile::kRecovered), "Cannot read " + path.string());
  return file;
}

TTree &get_tree(TFile &file, const char *name)
{
  auto *tree = file.Get<TTree>(name);
  require(tree, std::string("Missing ") + name + " in " + file.GetName());
  return *tree;
}

template <class T>
TTreeReaderValue<T> branch(TTreeReader &reader, const char *name)
{
  const auto *field = reader.GetTree()->GetBranch(name);
  require(field && field->GetEntries() == reader.GetTree()->GetEntries(),
          std::string("Missing or truncated branch ") + name);
  return TTreeReaderValue<T>(reader, name);
}

double numeric(const std::string &text)
{
  std::size_t end = 0;
  const double result = std::stod(text, &end);
  require(end == text.size(), "Invalid number " + text);
  return result;
}

std::map<std::string, Config> read_config(const fs::path &path)
{
  const std::array<std::string, 4> expected{"MB", "Jet10GeV", "Jet12GeV", "Jet20GeV"};
  std::ifstream input(path);
  require(bool(input), "Cannot open " + path.string());
  std::map<std::string, Config> result;
  std::set<std::string> seen;
  std::string line;
  while (std::getline(input, line))
  {
    std::istringstream fields(line);
    std::string sample, sigma, low, high, raw_cap, nominal, rest;
    if (!(fields >> sample) || sample[0] == '#') continue;
    require(bool(fields >> sigma >> low >> high >> raw_cap >> nominal) && !(fields >> rest) &&
                seen.insert(sample).second, "Invalid Run 29 configuration row " + line);
    Config config{numeric(sigma), numeric(low), numeric(high)};
    require(std::find(expected.begin(), expected.end(), sample) != expected.end() && nominal == "1" &&
                std::isfinite(config.sigma) && config.sigma > 0 && std::isfinite(config.low) &&
                config.low >= 0 && config.high > config.low, "Invalid nominal sample setup " + line);
    result.emplace(sample, config);
  }
  require(input.eof() && result.size() == expected.size(), "Incomplete nominal Run 29 configuration");
  double end = 0;
  for (const auto &sample : expected)
  {
    const auto &config = result.at(sample);
    require(config.low == end, "Gap or overlap in nominal truth windows");
    end = config.high;
  }
  return result;
}

std::vector<int> read_segments(const fs::path &file)
{
  require(fs::is_regular_file(fs::symlink_status(file)), "Missing frozen segment list " + file.string());
  std::ifstream input(file);
  std::vector<int> ids;
  std::string line;
  while (std::getline(input, line))
  {
    require(line.size() == 6 && line.find_first_not_of("0123456789") == std::string::npos,
            "Invalid frozen segment ID in " + file.string());
    const int id = std::stoi(line);
    require(ids.empty() || id > ids.back(), "Duplicate or unordered frozen segment IDs");
    ids.push_back(id);
  }
  require(input.eof(), "Incomplete frozen segment list");
  return ids;
}

struct Block
{
  fs::path path;
  std::size_t first, end;
};

std::vector<Block> read_blocks(const fs::path &folder, const std::vector<int> &ids)
{
  if (!fs::exists(folder))
  {
    require(ids.empty(), "Missing compact matches " + folder.string());
    return {};
  }
  const std::regex layout("matched_([0-9]{6})_([0-9]{6})[.]root");
  const auto locate = [&](int id) {
    auto found = std::lower_bound(ids.begin(), ids.end(), id);
    require(found != ids.end() && *found == id, "Compact block endpoint outside frozen segment list");
    return static_cast<std::size_t>(found - ids.begin());
  };
  std::vector<Block> out;
  for (const auto &entry : fs::directory_iterator(folder))
  {
    if (entry.path().extension() != ".root") continue;
    const auto name = entry.path().filename().string();
    std::smatch match;
    require(std::regex_match(name, match, layout) && fs::is_regular_file(entry.symlink_status()),
            "Unexpected compact ROOT file " + entry.path().string());
    out.push_back({entry.path(), locate(std::stoi(match[1])), locate(std::stoi(match[2])) + 1});
  }
  std::sort(out.begin(), out.end(), [](const auto &a, const auto &b) { return a.first < b.first; });
  std::size_t position = 0;
  for (const auto &block : out)
  {
    require(block.first == position && block.end > block.first, "Overlapping or missing compact blocks");
    position = block.end;
  }
  require(position == ids.size(), "Incomplete compact coverage of frozen lists");
  return out;
}

std::string title(TFile &file, const char *name)
{
  const auto *value = file.Get<TNamed>(name);
  require(value && *value->GetTitle(), std::string("Missing ") + name + " in " + file.GetName());
  return value->GetTitle();
}

std::vector<Long64_t> validate_index(TFile &file, const std::vector<int> &ids, const std::string &name,
                                    bool complete_event_tree)
{
  auto &tree = get_tree(file, "LFJetSegments");
  require(tree.GetEntries() == static_cast<Long64_t>(ids.size()), "Wrong merged segment count for " + name);
  TTreeReader reader(&tree);
  auto id = branch<Int_t>(reader, "segment"), n = branch<Int_t>(reader, "events");
  auto first = branch<Long64_t>(reader, ("first_" + name).c_str());
  auto count = branch<Long64_t>(reader, ("count_" + name).c_str());
  Long64_t next = 0;
  std::vector<Long64_t> counts;
  counts.reserve(ids.size());
  for (std::size_t i = 0; i < ids.size(); ++i)
  {
    require(reader.Next() && *id == ids[i] && *n == segment_events &&
                *first == next && *count >= 0 && *count <= segment_events &&
                (!complete_event_tree || *count == segment_events),
            "Merged " + name + " index differs from the frozen segment list");
    counts.push_back(*count);
    next += *count;
  }
  require(!reader.Next() && reader.GetEntryStatus() == TTreeReader::kEntryBeyondEnd &&
              next == get_tree(file, name.c_str()).GetEntries(), "Could not verify merged " + name + " exposure");
  return counts;
}

enum class JetStatus { lost, underthreshold, dropped_eta, dropped_overlap, selected };

const char *state_name(JetStatus state)
{
  switch (state)
  {
    case JetStatus::lost: return "lost_jet";
    case JetStatus::underthreshold: return "underthreshold";
    case JetStatus::dropped_eta: return "dropped_eta";
    case JetStatus::dropped_overlap: return "dropped_overlap";
    case JetStatus::selected: return "selected";
  }
  throw std::runtime_error("Invalid jet state");
}

struct JetState
{
  JetStatus status = JetStatus::lost;
  lambda_ks_jet::Jet jet{};

  bool selected() const { return status == JetStatus::selected; }
  const char *eta_band() const
  {
    if (status == JetStatus::lost) return "none";
    const double eta = std::abs(jet.eta);
    if (eta > lambda_ks_jet::jet_eta_acceptance) return "outside";
    return eta <= lambda_ks_jet::v0_eta_acceptance - lambda_ks_jet::pc_cone_radius ? "central" : "edge";
  }
};

struct JetFields
{
  TTreeReaderValue<std::vector<float>> e, pt, eta, phi;

  JetFields(TTreeReader &r, const std::string &prefix, const char *pt_name)
      : e(branch<std::vector<float>>(r, (prefix + "e").c_str())),
        pt(branch<std::vector<float>>(r, (prefix + pt_name).c_str())),
        eta(branch<std::vector<float>>(r, (prefix + "eta").c_str())),
        phi(branch<std::vector<float>>(r, (prefix + "phi").c_str())) {}

  JetState state()
  {
    using namespace lambda_ks_jet;
    if (e->size() != pt->size() || e->size() != eta->size() || e->size() != phi->size())
      throw std::runtime_error("Unequal R04 jet vector lengths");
    std::optional<Jet> lead;
    std::vector<Jet> eligible;
    for (std::size_t i = 0; i < pt->size(); ++i) {
      const Jet jet{pt->at(i), eta->at(i), phi->at(i)};
      if (!(e->at(i)>0) || !std::isfinite(e->at(i)) || !std::isfinite(jet.pt) ||
          jet.pt<0 || !std::isfinite(jet.eta) || !std::isfinite(jet.phi)) continue;
      if (!lead || lead->pt < jet.pt) lead=jet;
      if (eligible_jet(e->at(i),jet)) eligible.push_back(jet);
    }
    if (!lead) return {};
    if (eligible.empty()) return {JetStatus::underthreshold,*lead};
    if (std::abs(lead->eta) > jet_eta_acceptance) return {JetStatus::dropped_eta,*lead};
    const auto reference = pc_reference_jet(eligible, 0.4, 0.4);
    return reference ? JetState{JetStatus::selected,*reference}
                     : JetState{JetStatus::dropped_overlap,*lead};
  }
};

struct EventInput
{
  double z;
  JetState truth, reco;
  bool has_reco = false;
};

struct Vertices
{
  TTreeReader reader;
  TTreeReaderValue<Int_t> run, segment, event;
  TTreeReaderValue<Bool_t> has;
  TTreeReaderValue<Double_t> z;
  JetFields jets;

  explicit Vertices(TTree &tree)
      : reader(&tree), run(branch<Int_t>(reader, "run")), segment(branch<Int_t>(reader, "segment")),
        event(branch<Int_t>(reader, "event")), has(branch<Bool_t>(reader, "has_truth_pv")),
        z(branch<Double_t>(reader, "truth_pv_z")), jets(reader, "truth_jet_r04_", "pt") {}

  std::map<int, EventInput> next_segment(int id)
  {
    std::map<int, EventInput> rows;
    for (int i = 0; i < segment_events; ++i)
    {
      if (!reader.Next() || *run != 29 || *segment != id || *event < 0)
        throw std::runtime_error("Wrong truth event identity in segment " + std::to_string(id));
      const double vertex = *has ? *z : std::numeric_limits<double>::quiet_NaN();
      if (!rows.emplace(*event, EventInput{vertex, jets.state(), {}, false}).second)
        throw std::runtime_error("Duplicate truth event in segment " + std::to_string(id));
    }
    return rows;
  }
};

struct RecoJets
{
  TTreeReader reader;
  TTreeReaderValue<Int_t> run, segment, event;
  JetFields jets;

  explicit RecoJets(TTree &tree)
      : reader(&tree), run(branch<Int_t>(reader, "run_id")), segment(branch<Int_t>(reader, "segment")),
        event(branch<Int_t>(reader, "event_id")), jets(reader, "unsubjet04_", "pt_calib") {}

  void next_segment(int id, Long64_t count, std::map<int, EventInput> &rows)
  {
    for (Long64_t i = 0; i < count; ++i)
    {
      if (!reader.Next() || *run != 29 || *segment != id)
        throw std::runtime_error("Wrong reco event identity in segment " + std::to_string(id));
      const auto found = rows.find(*event);
      if (found == rows.end() || found->second.has_reco)
        throw std::runtime_error("Wrong or duplicate reco event in segment " + std::to_string(id));
      found->second.reco = jets.state();
      found->second.has_reco = true;
    }
  }
};

struct CandidateReader
{
  TTreeReader reader;
  TTreeReaderValue<Int_t> run, segment, event, id, pdg, primary, parent, parent_pdg, xi, truth_region, reco_region;
  TTreeReaderValue<Bool_t> xi_root, pair, selected;
  TTreeReaderValue<Double_t> px, py, pz, production_z;
  TTreeReaderValue<Float_t> reco_pt, reco_eta, reco_z;
  TTreeReaderArray<Float_t> daughter_px, daughter_py, daughter_pz;

  explicit CandidateReader(TTree &tree)
      : reader(&tree), run(branch<Int_t>(reader, "run")), segment(branch<Int_t>(reader, "segment")),
        event(branch<Int_t>(reader, "event")), id(branch<Int_t>(reader, "mother_id")), pdg(branch<Int_t>(reader, "pdg")),
        primary(branch<Int_t>(reader, "primary_id")), parent(branch<Int_t>(reader, "parent_id")),
        parent_pdg(branch<Int_t>(reader, "parent_pdg")), xi(branch<Int_t>(reader, "xi_origin")),
        truth_region(branch<Int_t>(reader, "truth_region")), reco_region(branch<Int_t>(reader, "reco_region")),
        xi_root(branch<Bool_t>(reader, "xi_root")), pair(branch<Bool_t>(reader, "pair")),
        selected(branch<Bool_t>(reader, "selected")), px(branch<Double_t>(reader, "px")),
        py(branch<Double_t>(reader, "py")), pz(branch<Double_t>(reader, "pz")),
        production_z(branch<Double_t>(reader,"truth_production_z")),
        reco_pt(branch<Float_t>(reader, "reco_pt")), reco_eta(branch<Float_t>(reader, "reco_eta")),
        reco_z(branch<Float_t>(reader,"reco_pv_z")),
        daughter_px(reader, "daughter_px"),
        daughter_py(reader, "daughter_py"), daughter_pz(reader, "daughter_pz") {}

  MatchedV0 next(int expected_segment, int expected_event)
  {
    if (!reader.Next() || *run != 29 || *segment != expected_segment || *event != expected_event ||
        daughter_px.GetSize() != 2 || daughter_py.GetSize() != 2 || daughter_pz.GetSize() != 2)
      throw std::runtime_error("Missing or unjoined matched V0 row in compact input");
    MatchedV0 row;
    row.mother_id = *id; row.pdg = *pdg; row.primary_id = *primary; row.parent_id = *parent;
    row.parent_pdg = *parent_pdg; row.xi_origin = *xi; row.xi_root = *xi_root;
    row.pair = *pair; row.selected = *selected; row.truth_region = *truth_region; row.reco_region = *reco_region;
    row.truth_production_z=*production_z; row.reco_pv_z=*reco_z;
    row.px = *px; row.py = *py; row.pz = *pz; row.reco_pt = *reco_pt; row.reco_eta = *reco_eta;
    for (int i = 0; i < 2; ++i)
    {
      row.daughter_px[i] = daughter_px[i]; row.daughter_py[i] = daughter_py[i]; row.daughter_pz[i] = daughter_pz[i];
    }
    return row;
  }
};

struct Counters
{
  long long truth = 0, selected = 0, selected_inside = 0, pair = 0, pair_inside = 0;

  void add(const MatchedV0 &row, bool accepted)
  {
    ++truth;
    selected += row.selected;
    pair += row.pair;
    selected_inside += row.selected && accepted;
    pair_inside += row.pair && accepted;
  }
};

struct Counts
{
  std::map<PVKey, Counters> pv;
  std::map<PTKey, Counters> pt;
  std::map<EtaKey, Counters> eta;
  std::map<JointKey, long long> joint;
  long long events = 0, kept = 0, missing_pv = 0, primary = 0;
};

int jet_bin(const JetState &jet)
{
  if (jet.status == JetStatus::lost) return -1;
  return static_cast<int>(std::lower_bound(jet_edges.begin() + 1, jet_edges.end(), jet.jet.pt) - jet_edges.begin() - 1);
}

std::optional<int> z_bin(double z)
{
  if (!std::isfinite(z)) return std::nullopt;
  const double bin = std::floor(z / z_width);
  if (bin < std::numeric_limits<int>::min() || bin > std::numeric_limits<int>::max())
    throw std::runtime_error("Truth PV z exceeds the representable bin range");
  return static_cast<int>(bin);
}

void count_candidate(Counts &counts, const MatchedV0 &row, const EventInput &event)
{
  const auto mother = lfmc::unpack(row);
  if (lfmc::origin(mother) != "Primary") return;
  ++counts.primary;
  const auto species = lfmc::species(row.pdg);
  const double pt = std::hypot(row.px, row.py);
  const double eta = lfmc::pseudorapidity(row.px, row.py, row.pz);
  const bool truth_ref = event.truth.selected(), reco_ref = event.reco.selected();
  if ((row.truth_region && !(std::abs(eta) < lambda_ks_jet::v0_eta_acceptance)) ||
      (row.selected && !(std::abs(row.reco_eta) < lambda_ks_jet::v0_eta_acceptance)))
    throw std::runtime_error("V0 failed the current eta selection. Rebuild compact matches with the |eta|<1.1 cut.");
  const bool fiducial=lfmc::truth_fiducial(eta,row.truth_production_z);
  if ((row.truth_region && !fiducial) || (row.selected && !lfmc::in_vertex_window(row.reco_pv_z)))
    throw std::runtime_error("Mismatched vertex cuts in compact tree");
  const auto truth = fiducial ? lfmc::assigned(truth_ref, event.truth.jet.pt, row.truth_region, pt) : lfmc::Bin{};
  const auto reco = row.selected ? lfmc::assigned(reco_ref, event.reco.jet.pt, row.reco_region, row.reco_pt) : lfmc::Bin{};
  const std::string truth_region = !lfmc::in_vertex_window(row.truth_production_z) ? "outside_z" :
                           !fiducial ? "outside_eta" : truth_ref ? (truth.region == "out" ? "outcone" : truth.region) : state_name(event.truth.status);
  const auto reco_region = !row.selected ? "lost_candidate" :
                           !reco_ref ? state_name(event.reco.status) : reco.region == "out" ? "outcone" : reco.region;
  ++counts.joint[{species, truth_region, jet_bin(event.truth), truth.pt,
                 reco_region, jet_bin(event.reco), row.selected ? reco.pt : -1,
                 state_name(event.truth.status), state_name(event.reco.status), event.truth.eta_band(), event.reco.eta_band()}];

  // Keep migrations above, including outside-z mothers entering the reco window.
  if (!fiducial) return;
  const int z=std::min(int(std::floor(row.truth_production_z/z_width)),int(lfmc::vertex_max_cm/z_width)-1);
  const bool accepted = lfmc::accepted(mother, daughter_pt_min);
  const auto add = [&](const std::string &region, const std::string &jet, int bin) {
    if (jet == "pt5_10") return;
    const PTKey key{species, region, jet, bin};
    counts.pt[key].add(row, accepted);
    if (region != "Inclusive") counts.eta[{key, event.truth.eta_band()}].add(row, accepted);
    counts.pv[{species, region, jet, z, bin}].add(row, accepted);
  };
  truth.visit(add);
  if (lfmc::inclusive(pt, eta)) add("Inclusive", "all", truth.pt);
}

bool agrees(const JetState &jet, bool chosen, float pt, float eta, float phi)
{
  if (jet.selected() != chosen) return false;
  return !chosen || (jet.jet.pt == pt && jet.jet.eta == eta && jet.jet.phi == phi);
}

void scan_block(const Block &block, const std::vector<int> &ids, Vertices &vertices, RecoJets &reco_source,
                const std::vector<Long64_t> &reco_rows, const Config &config, const std::string &sample,
                const std::string &digest, std::optional<double> &min_weight, Counts &counts)
{
  TDirectory::TContext restore;
  auto file = open_file(block.path);
  const auto *schema = file->Get<TParameter<int>>("lfmc_match_version");
  const auto *threshold = file->Get<TParameter<double>>("lfmc_match_min_weight");
  require(schema && schema->GetVal() == lfmc::vertex_schema && title(*file, "lfmc_match_selection")==lfmc::match_selection && threshold && std::isfinite(threshold->GetVal()) &&
              threshold->GetVal() >= 0 && title(*file, "lfmc_match_sample") == sample &&
              title(*file, "lfmc_match_digest") == digest, "Compact provenance differs from merged truth data");
  if (!min_weight) min_weight = threshold->GetVal();
  require(*min_weight == threshold->GetVal(), "Mixed compact match thresholds");

  auto &tree = get_tree(*file, "match_events"), &mothers = get_tree(*file, "matched_v0");
  require(tree.GetEntries() == static_cast<Long64_t>(block.end - block.first) * segment_events,
          "Incorrect compact event exposure");
  tree.SetCacheSize(8 * 1024 * 1024);
  mothers.SetCacheSize(8 * 1024 * 1024);
  TTreeReader events(&tree);
  CandidateReader candidates(mothers);
  auto run = branch<Int_t>(events, "run"), id = branch<Int_t>(events, "segment"), event = branch<Int_t>(events, "event");
  auto truth_ref = branch<Bool_t>(events, "truth_ref"), reco_ref = branch<Bool_t>(events, "reco_ref");
  auto truth_jet = branch<Float_t>(events, "truth_jet_pt"), reco_jet = branch<Float_t>(events, "reco_jet_pt");
  auto truth_eta = branch<Float_t>(events, "truth_jet_eta"), reco_eta = branch<Float_t>(events, "reco_jet_eta");
  auto truth_phi = branch<Float_t>(events, "truth_jet_phi"), reco_phi = branch<Float_t>(events, "reco_jet_phi");
  auto has_reco = branch<Bool_t>(events, "has_reco_jets");
  auto lead = branch<Double_t>(events, "lead_truth_pt");
  auto end = branch<UInt_t>(events, "n_matched_v0");
  for (auto i = block.first; i < block.end; ++i)
  {
    auto pv = vertices.next_segment(ids[i]);
    reco_source.next_segment(ids[i], reco_rows.at(i), pv);
    int previous = -1;
    for (int row_index = 0; row_index < segment_events; ++row_index)
    {
      if (!events.Next() || *run != 29 || *id != ids[i] || *event <= previous)
        throw std::runtime_error("Incorrect compact event identity at original segment " + std::to_string(ids[i]));
      previous = *event;
      auto vertex = pv.find(*event);
      if (vertex == pv.end()) throw std::runtime_error("No original truth PV event in compact join");
      const auto input = vertex->second;
      const auto z = z_bin(input.z);
      pv.erase(vertex);
      if (input.has_reco != *has_reco ||
          !agrees(input.truth, *truth_ref, *truth_jet, *truth_eta, *truth_phi) ||
          !agrees(input.reco, *reco_ref, *reco_jet, *reco_eta, *reco_phi))
        throw std::runtime_error("Compact reference differs from current |eta_jet|<=0.7 selection in original segment " +
                                 std::to_string(ids[i]) + ", event " + std::to_string(*event));
      if (!std::isfinite(*lead) || *lead < 0) throw std::runtime_error("Invalid leading truth jet pT");
      const bool kept = *lead >= config.low && *lead < config.high;
      ++counts.events;
      counts.kept += kept;
      counts.missing_pv += kept && !z;
      std::vector<int> mother_ids;
      for (unsigned v = 0; v < *end; ++v)
      {
        const auto mother = candidates.next(*id, *event);
        if (std::find(mother_ids.begin(), mother_ids.end(), mother.mother_id) != mother_ids.end())
          throw std::runtime_error("Duplicate V0 mother in matched_v0");
        mother_ids.push_back(mother.mother_id);
        if (kept) count_candidate(counts, mother, input);
      }
    }
    require(pv.empty(), "Unmatched truth PV entries in segment");
  }
  require(!events.Next() && events.GetEntryStatus() == TTreeReader::kEntryBeyondEnd &&
              !candidates.reader.Next() &&
              (!mothers.GetEntries() || candidates.reader.GetEntryStatus() == TTreeReader::kEntryBeyondEnd),
          "Compact input has unread or unjoined entries");
}

struct PVWeights
{
  double truth = 0, selected = 0, selected_inside = 0, pair = 0, pair_inside = 0;
  double variance = 0, selected_variance = 0;

  void add(const Counters &c, double weight)
  {
    truth += c.truth * weight;
    selected += c.selected * weight;
    selected_inside += c.selected_inside * weight;
    pair += c.pair * weight;
    pair_inside += c.pair_inside * weight;
    variance += c.truth * weight * weight;
    selected_variance += c.selected * weight * weight;
  }
};
struct JointWeights
{
  long long raw = 0;
  double weighted = 0, variance = 0;
};

std::ofstream output_file(const fs::path &path, const char *header)
{
  std::ofstream file;
  file.exceptions(std::ios::badbit | std::ios::failbit);
  file.open(path);
  file << std::setprecision(17) << header << '\n';
  return file;
}

void write_efficiency_fields(std::ostream &out, const PVWeights &counts)
{
  const double no_denominator = std::numeric_limits<double>::quiet_NaN();
  const double outside = counts.selected - counts.selected_inside;
  out << counts.truth << ',' << counts.selected << ',' << counts.selected_inside << ',' << counts.pair
      << ',' << counts.pair_inside << ',' << counts.variance << ',' << counts.selected_variance << ','
      << (counts.selected > 0 ? outside / counts.selected : no_denominator) << ','
      << (counts.truth > 0 ? outside / counts.truth : no_denominator) << '\n';
}

void write_counts(const fs::path &dir, const std::map<PVKey, PVWeights> &pv,
                  const std::map<PTKey, PVWeights> &pt, const std::map<EtaKey, PVWeights> &eta,
                  const std::map<JointKey, JointWeights> &joint)
{
  constexpr auto measures = "T,F,K,Pair,M,sumw2_T,sumw2_F,F_minus_K_over_F,F_minus_K_over_T";
  auto output = output_file(dir / "pvz_counts.csv",
                            (std::string("sample,fold,species,region,jet,z_low,z_high,bin,") + measures).c_str());
  std::set<int> z_values;
  for (const auto &entry : pv) z_values.insert(std::get<3>(entry.first));
  const auto write = [&](const std::string &species, const std::string &region, const std::string &jet, int z, int bin) {
    const auto it = pv.find({species, region, jet, z, bin});
    const auto c = it == pv.end() ? PVWeights{} : it->second;
    output << "nominal,all," << species << ',' << region << ',' << jet << ',' << z * z_width << ','
           << (z + 1.) * z_width << ',' << bin << ',';
    write_efficiency_fields(output, c);
  };
  for (const auto &species : species_names)
    for (int z : z_values)
      for (int bin = 0; bin < static_cast<int>(lambda_ks_jet::v0_pt_edges.size()) - 1; ++bin)
      {
        for (const auto &region : cones)
        {
          write(species, region, "pt5_inf", z, bin);
          write(species, region, "pt10_inf", z, bin);
        }
        write(species, "Inclusive", "all", z, bin);
      }
  output.close();
  const auto &edges = lambda_ks_jet::v0_pt_edges;
  auto pt_output = output_file(dir / "outside_pt_counts.csv",
      (std::string("sample,fold,species,region,jet,bin,pt_low,pt_high,") + measures).c_str());
  auto eta_output = output_file(dir / "outside_eta_counts.csv",
      (std::string("sample,fold,species,region,jet,bin,pt_low,pt_high,jet_eta_band,") + measures).c_str());
  const auto pt_label = [&](std::ostream &stream, const PTKey &key) {
    const auto &[species, cone, jet, bin] = key;
    stream << "nominal,all," << species << ',' << cone << ',' << jet << ',' << bin << ','
           << edges[bin] << ',' << edges[bin + 1] << ',';
  };
  for (const auto &species : species_names)
    for (int bin = 0; bin + 1 < static_cast<int>(edges.size()); ++bin)
    {
      const PTKey inclusive{species, "Inclusive", "all", bin};
      pt_label(pt_output, inclusive);
      const auto in = pt.find(inclusive);
      write_efficiency_fields(pt_output, in == pt.end() ? PVWeights{} : in->second);
      for (const auto &cone : cones)
        for (const auto *jet : {"pt5_inf", "pt10_inf"})
        {
          const PTKey key{species, cone, jet, bin};
          pt_label(pt_output, key);
          const auto found = pt.find(key);
          write_efficiency_fields(pt_output, found == pt.end() ? PVWeights{} : found->second);
          for (const auto *band : {"central", "edge"})
          {
            const auto selected = eta.find({key, band});
            pt_label(eta_output, key);
            eta_output << band << ',';
            write_efficiency_fields(eta_output, selected == eta.end() ? PVWeights{} : selected->second);
          }
        }
    }
  pt_output.close();
  eta_output.close();

  auto response = output_file(dir / "joint_response.csv",
      "sample,fold,species,truth_region,truth_jet_bin,truth_jet_low,truth_jet_high,truth_v0_bin,"
      "reco_region,reco_jet_bin,reco_jet_low,reco_jet_high,reco_v0_bin,raw,sumw,sumw2,"
      "truth_jet_state,reco_jet_state,truth_jet_eta_band,reco_jet_eta_band");
  const auto bounds = [&](int bin) {
    const double invalid = std::numeric_limits<double>::quiet_NaN();
    return std::make_pair(bin < 0 ? invalid : jet_edges.at(bin),
                         bin < 0 ? invalid : bin + 1 == static_cast<int>(jet_edges.size()) ?
                         std::numeric_limits<double>::infinity() : jet_edges.at(bin + 1));
  };
  for (const auto &[key, weights] : joint)
  {
    const auto &[species, truth_region, truth_jet, truth_v0, reco_region, reco_jet, reco_v0,
                truth_state, reco_state, truth_eta, reco_eta] = key;
    const auto [tl, th] = bounds(truth_jet);
    const auto [rl, rh] = bounds(reco_jet);
    response << "nominal,all," << species << ',' << truth_region << ',' << truth_jet << ',' << tl << ',' << th << ','
             << truth_v0 << ',' << reco_region << ',' << reco_jet << ',' << rl << ',' << rh << ',' << reco_v0
             << ',' << weights.raw << ',' << weights.weighted << ',' << weights.variance << ','
             << truth_state << ',' << reco_state << ',' << truth_eta << ',' << reco_eta << '\n';
  }
  response.close();
}

struct DraftDirectory
{
  fs::path path;
  ~DraftDirectory() { std::error_code error; fs::remove_all(path, error); }
};
}  // namespace

int main(int argc, char **argv)
try
{
  if (argc != 5 && argc != 6)
  {
    std::cerr << "Usage: pvz_counts MC_ROOT_DIR SNAPSHOT OUT_DIR RUN29_TSV [MATCH_TAG]\n";
    return 2;
  }
  const fs::path root = argv[1], output = argv[3];
  const std::string snapshot = argv[2];
  const std::string match_tag = argc == 6 ? argv[5] : snapshot+"_eta07_z10";
  for (const auto &tag : {snapshot, match_tag})
    require(!tag.empty() && tag.find_first_not_of("ABCDEFGHIJKLMNOPQRSTUVWXYZabcdefghijklmnopqrstuvwxyz0123456789_-") ==
                std::string::npos, "Invalid snapshot or compact match tag");
  fs::create_directories(output);
  const auto draft_path = output / (".pvz_counts-" + std::string(TUUID().AsString()));
  require(fs::create_directory(draft_path), "Cannot stage PV z tables");
  const DraftDirectory draft{draft_path};
  auto qa = output_file(draft.path / "pvz_qa.csv",
                        "source_sample,input_segments,input_events,sliced_events,sliced_events_without_truth_pvz,primary_compact_mothers,weight_pb,daughter_pt_min");
  std::map<PVKey, PVWeights> pv;
  std::map<PTKey, PVWeights> pt;
  std::map<EtaKey, PVWeights> eta;
  std::map<JointKey, JointWeights> joint;
  std::optional<double> threshold;
  std::string expected_digest;
  long long n_events = 0;
  for (const auto &[sample, config] : read_config(argv[4]))
  {
    TDirectory::TContext restore;
    const auto merged = root / sample / "merge" / snapshot;
    const auto ids = read_segments(merged / "segment_list.txt");
    const auto blocks = read_blocks(root / sample / "match" / match_tag, ids);
    if (ids.empty()) continue;
    auto truth = open_file(merged / "all_mctruth_29.root");
    const auto digest = title(*truth, "LFJetCode");
    if (expected_digest.empty()) expected_digest = digest;
    require(digest == expected_digest && title(*truth, "LFJetSample") == sample, "Mixed merged truth provenance");
    auto reco = open_file(merged / "all_jet_reco_29.root");
    require(title(*reco, "LFJetCode") == digest && title(*reco, "LFJetSample") == sample,
            "Mixed merged reco provenance");
    validate_index(*truth, ids, "truth_jet", true);
    const auto reco_rows = validate_index(*reco, ids, "jettree", false);
    auto &truth_tree = get_tree(*truth, "truth_jet");
    auto &reco_tree = get_tree(*reco, "jettree");
    const auto exposure = static_cast<Long64_t>(ids.size()) * segment_events;
    require(truth_tree.GetEntries() == exposure, "Incorrect merged truth_jet exposure");
    truth_tree.SetCacheSize(8 * 1024 * 1024);
    reco_tree.SetCacheSize(8 * 1024 * 1024);
    Vertices vertices(truth_tree);
    RecoJets reco_jets(reco_tree);
    Counts counts;
    for (const auto &block : blocks)
      scan_block(block, ids, vertices, reco_jets, reco_rows, config, sample, digest, threshold, counts);
    require(!vertices.reader.Next() && vertices.reader.GetEntryStatus() == TTreeReader::kEntryBeyondEnd &&
                counts.events == exposure, "Incomplete truth PV coverage");
    require(!reco_jets.reader.Next() &&
                (!reco_tree.GetEntries() || reco_jets.reader.GetEntryStatus() == TTreeReader::kEntryBeyondEnd),
            "Incomplete merged reco jet coverage");
    const double weight = config.sigma / exposure;
    n_events += counts.events;
    for (const auto &[key, value] : counts.pv) pv[key].add(value, weight);
    for (const auto &[key, value] : counts.pt) pt[key].add(value, weight);
    for (const auto &[key, value] : counts.eta) eta[key].add(value, weight);
    for (const auto &[key, raw] : counts.joint)
    {
      auto &sum = joint[key];
      sum.raw += raw;
      sum.weighted += raw * weight;
      sum.variance += raw * weight * weight;
    }
    qa << sample << ',' << ids.size() << ',' << counts.events << ',' << counts.kept << ',' << counts.missing_pv
       << ',' << counts.primary << ',' << weight << ',' << daughter_pt_min << '\n';
    std::cout << sample << ": read " << counts.events << " events, sliced " << counts.kept
              << ", missing PV z " << counts.missing_pv << std::endl;
  }
  require(n_events > 0, "No nominal frozen-snapshot events");
  qa.close();
  write_counts(draft.path, pv, pt, eta, joint);
  for (const auto *file : {"pvz_counts.csv", "outside_pt_counts.csv", "outside_eta_counts.csv", "joint_response.csv", "pvz_qa.csv"})
    fs::rename(draft.path / file, output / file);
  std::cout << "Wrote PV z and joint response tables in " << output << '\n';
}
catch (const std::exception &error)
{
  std::cerr << "PV z counts failed: " << error.what() << '\n';
  return 1;
}
