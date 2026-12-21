#include "../mc/exposure.h"
// Build: c++ -O2 plot/edge_check.cc mc/match_io.cc $(root-config --cflags --libs) -o edge_check
// Run: edge_check MC_ROOT_DIR MERGE_SNAPSHOT OUT_DIR RUN29_TSV [MATCH_TAG] [MIN_WEIGHT]
#include "../mc/analysis.h"
#include "../mc/manifest.h"
#include "../include/lfjet_csv.h"

#include <algorithm>
#include <array>
#include <cmath>
#include <filesystem>
#include <fstream>
#include <iostream>
#include <limits>
#include <map>
#include <regex>
#include <set>
#include <sstream>
#include <stdexcept>
#include <string>
#include <tuple>
#include <vector>

namespace
{
namespace fs = std::filesystem;
using lfmc::Row;
constexpr int events_per_segment = 1000;
constexpr double radius = 0.4, pi = 3.14159265358979323846, axis_match_dr = 0.2;
constexpr std::array<int, 2> thresholds{5, 10};
constexpr std::array<double, 9> jet_edges{5, 10, 15, 20, 25, 30, 40, 60, 100};
const std::array<std::string, 3> species{"Kshort", "Lambda", "LambdaBar"};
const std::array<std::string, 4> cones{"JC", "PC+", "PC-", "PC"};
const std::array<std::string, 2> bands{"central", "edge"};
const std::array<std::string, 3> folds{"train", "test", "all"};
const std::array<std::string, 4> samples{"MB", "Jet10GeV", "Jet12GeV", "Jet20GeV"};
constexpr double central_eta = lambda_ks_jet::v0_eta_acceptance - radius;

void require(bool ok, const std::string &message)
{
  if (!ok) throw std::runtime_error(message);
}

struct Config
{
  double sigma, low, high;
};

std::map<std::string, Config> read_config(const fs::path &path)
{
  std::ifstream input(path);
  require(bool(input), "Cannot open " + path.string());
  std::set<std::string> unique;
  std::map<std::string, Config> result;
  for (std::string line; std::getline(input, line);)
  {
    std::istringstream row(line);
    std::string name, sigma, lo, hi, raw_cap, include, unused;
    if (!(row >> name) || name[0] == '#') continue;
    require(bool(row >> sigma >> lo >> hi >> raw_cap >> include) && !(row >> unused) && unique.insert(name).second,
            "Invalid or duplicate Run 29 configuration row");
    const Config c{lfmc::as_double(sigma), lfmc::as_double(lo), lfmc::as_double(hi)};
    require(std::find(samples.begin(), samples.end(), name) != samples.end() && include == "1" &&
                std::isfinite(c.sigma) && c.sigma > 0 && std::isfinite(c.low) && c.low >= 0 && c.high > c.low,
            "Invalid nominal sample setup " + line);
    result.emplace(name, c);
  }
  require(input.eof() && result.size() == samples.size(), "Incomplete nominal Run 29 setup");
  double end = 0;
  for (const auto &sample : samples)
  {
    require(result.at(sample).low == end, "Gap or overlap between nominal truth slices");
    end = result.at(sample).high;
  }
  return result;
}

std::vector<int> read_segments(const fs::path &path)
{
  require(fs::is_regular_file(fs::symlink_status(path)), "Missing segment list " + path.string());
  std::ifstream input(path);
  std::vector<int> ids;
  for (std::string line; std::getline(input, line);)
  {
    require(line.size() == 6 && line.find_first_not_of("0123456789") == std::string::npos,
            "Invalid segment ID in " + path.string());
    const int id = lfmc::as_int(line);
    require(ids.empty() || ids.back() < id, "Duplicate or unordered snapshot segment IDs");
    ids.push_back(id);
  }
  require(input.eof(), "Cannot read segment list " + path.string());
  return ids;
}

struct Block
{
  fs::path file;
  std::size_t first, end;
};

std::vector<Block> read_blocks(const fs::path &folder, const std::vector<int> &ids)
{
  if (!fs::exists(folder))
  {
    require(ids.empty(), "Missing match directory " + folder.string());
    return {};
  }
  const std::regex pattern("matched_([0-9]{6})_([0-9]{6})[.]root");
  const auto position = [&](int id) {
    const auto found = std::lower_bound(ids.begin(), ids.end(), id);
    require(found != ids.end() && *found == id, "Compact match filename outside frozen segment IDs");
    return static_cast<std::size_t>(found - ids.begin());
  };
  std::vector<Block> result;
  for (const auto &entry : fs::directory_iterator(folder))
  {
    if (entry.path().extension() != ".root") continue;
    const auto name = entry.path().filename().string();
    std::smatch match;
    require(std::regex_match(name, match, pattern) && fs::is_regular_file(entry.symlink_status()),
            "Unexpected compact match file " + entry.path().string());
    result.push_back({entry.path(), position(lfmc::as_int(match[1])), position(lfmc::as_int(match[2])) + 1});
  }
  std::sort(result.begin(), result.end(), [](const auto &a, const auto &b) { return a.first < b.first; });
  std::size_t covered = 0;
  for (const auto &block : result)
  {
    require(block.first == covered && block.end > block.first, "Overlapping or missing compact segment ranges");
    covered = block.end;
  }
  require(covered == ids.size(), "Incomplete frozen segment coverage in " + folder.string());
  return result;
}

std::string jet_group(int threshold)
{
  return threshold == 5 ? "pt5_inf" : "pt10_inf";
}

const char *eta_band(float eta)
{
  return std::abs(eta) <= central_eta ? "central" : "edge";
}

int eta_bin(float eta)
{
  // 22 intervals of width 0.1 within the selected signed eta range.
  return std::clamp(static_cast<int>(std::floor(10.0 * (eta + 1.1))), 0, 21);
}

int jet_bin(bool ref, float pt)
{
  if (!ref) return -1;
  return static_cast<int>(std::lower_bound(jet_edges.begin() + 1, jet_edges.end(), pt) - jet_edges.begin() - 1);
}

std::pair<std::string, std::string> jet_bounds(int bin)
{
  if (bin < 0) return {"", ""};
  const auto index = static_cast<std::size_t>(bin);
  return {lfmc::number(jet_edges.at(index)), index + 1 == jet_edges.size() ? "inf" : lfmc::number(jet_edges.at(index + 1))};
}

using AreaKey = std::tuple<int, std::string, std::string, int>; // threshold, level, eta band, signed eta bin
using ResponseKey = std::tuple<int, std::string, std::string, int, std::string, std::string, int, std::string>;
using CountKey = std::tuple<int, std::string, std::string, std::string, int>; // threshold, band, region, species, V0 bin

struct Area
{
  long long events = 0;
  double area = 0;
};

struct V0Counts
{
  // Truth primary, reco primary, reco charged Xi, neutral Xi, other, unknown.
  std::array<long long, 6> counts{};
};

struct Raw
{
  long long input = 0, kept = 0;
  std::map<AreaKey, Area> areas;
  std::map<ResponseKey, long long> response;
  std::map<CountKey, V0Counts> v0;
};

void validate_ref(bool selected, float pt, float eta, float phi)
{
  if (selected && (!std::isfinite(pt) || !std::isfinite(eta) || !std::isfinite(phi) ||
                   pt <= 5 || std::abs(eta) > lambda_ks_jet::jet_eta_acceptance))
    throw std::runtime_error("Compact reference jet violates pT>5 or the current strict |eta_jet|<=0.7 acceptance");
}

const char *jet_status(bool selected, float pt, int threshold, bool reco_data)
{
  if (selected) return pt > threshold ? "selected" : "below_threshold";
  return reco_data ? "no_selected_reference" : "no_reco_event";
}

void fill_jets(Raw &raw, const lfmc::MatchEvent &event)
{
  const auto count_area = [&](int cut, const char *level, float eta) {
    const double visible = pi * radius * radius * lambda_ks_jet::visible_cone_fraction(eta, radius);
    for (int group : {-1, eta_bin(eta)})
    {
      auto &entry = raw.areas[{cut, level, eta_band(eta), group}];
      ++entry.events;
      entry.area += visible;
    }
  };
  for (const int cut : thresholds)
  {
    const bool truth = event.truth_ref && event.truth_jet_pt > cut;
    const bool reco = event.reco_ref && event.reco_jet_pt > cut;
    if (truth) count_area(cut, "truth", event.truth_jet_eta);
    if (reco) count_area(cut, "reco", event.reco_jet_eta);
    const char *state = "neither";
    if (truth && reco)
    {
      const double dr = std::hypot(event.truth_jet_eta - event.reco_jet_eta,
                                  std::remainder(event.truth_jet_phi - event.reco_jet_phi, 2 * pi));
      state = dr < axis_match_dr ? "axis_matched" : "axis_mismatch";
    }
    else if (truth) state = "miss";
    else if (reco) state = "feed_in";
    ++raw.response[{cut, jet_status(event.truth_ref,event.truth_jet_pt,cut,true),
                    event.truth_ref ? eta_band(event.truth_jet_eta) : "none", jet_bin(event.truth_ref,event.truth_jet_pt),
                    jet_status(event.reco_ref,event.reco_jet_pt,cut,event.has_reco_jets),
                    event.reco_ref ? eta_band(event.reco_jet_eta) : "none", jet_bin(event.reco_ref,event.reco_jet_pt), state}];
  }
}

void fill_v0(Raw &raw, const lfmc::MatchEvent &event, const lfmc::MatchedV0 &v)
{
  const auto mother = lfmc::unpack(v);
  const auto source = lfmc::origin(mother);
  const double truth_eta = lfmc::pseudorapidity(v.px, v.py, v.pz);
  if ((v.truth_region && !(std::abs(truth_eta) < lambda_ks_jet::v0_eta_acceptance)) ||
      (v.selected && !(std::abs(v.reco_eta) < lambda_ks_jet::v0_eta_acceptance)))
    throw std::runtime_error("Compact V0 candidate violates the |eta_V0|<1.1 acceptance");
  const auto name = lfmc::species(v.pdg);
  if (v.selected && !lfmc::in_vertex_window(v.reco_pv_z)) throw std::runtime_error("Invalid reconstructed PV");
  const auto truth = lfmc::truth_fiducial(truth_eta,v.truth_production_z) ?
    lfmc::assigned(event.truth_ref, event.truth_jet_pt, v.truth_region, std::hypot(v.px, v.py)) : lfmc::Bin{};
  const auto reco = v.selected ? lfmc::assigned(event.reco_ref,event.reco_jet_pt,v.reco_region,v.reco_pt) : lfmc::Bin{};
  const std::size_t origin_index = source == "Primary" ? 1 : source == "XiCharged" ? 2 :
                                   source == "XiNeutral" ? 3 : source == "Other" ? 4 : 5;
  const auto fill = [&](int cut, const lfmc::Bin &where, const char *band, std::size_t index) {
    ++raw.v0[{cut,band,where.region,name,where.pt}].counts[index];
    if (where.region != "JC") ++raw.v0[{cut,band,"PC",name,where.pt}].counts[index];
  };
  for (const int cut : thresholds)
  {
    if (source == "Primary" && truth.valid() && event.truth_jet_pt > cut)
      fill(cut, truth, eta_band(event.truth_jet_eta), 0);
    if (reco.valid() && event.reco_jet_pt > cut)
      fill(cut, reco, eta_band(event.reco_jet_eta), origin_index);
  }
}

void add_event(Raw &raw, const Config &config, const lfmc::MatchEvent &event,
               const std::vector<lfmc::MatchedV0> &mothers)
{
  if (!std::isfinite(event.lead_truth_pt) || event.lead_truth_pt < 0)
    throw std::runtime_error("Invalid compact leading truth jet pT");
  ++raw.input;
  if (!(event.lead_truth_pt >= config.low && event.lead_truth_pt < config.high)) return;
  ++raw.kept;
  validate_ref(event.truth_ref,event.truth_jet_pt,event.truth_jet_eta,event.truth_jet_phi);
  validate_ref(event.reco_ref,event.reco_jet_pt,event.reco_jet_eta,event.reco_jet_phi);
  fill_jets(raw, event);
  for (const auto &mother : mothers) fill_v0(raw, event, mother);
}

void scan(const Block &block, const std::vector<int> &ids, const std::string &sample, const Config &config,
          double min_weight, std::array<Raw, 2> &raw)
{
  auto position = block.first;
  int events = 0;
  lfmc::read_match(block.file.string(), sample, lfmc::expected_code, min_weight,
    [&](const auto &event, const auto &mothers, const auto &) {
      if (position == block.end || event.segment != ids[position])
        throw std::runtime_error("Unexpected segment or event exposure in " + block.file.string());
      add_event(raw[event.segment % 2], config, event, mothers);
      if (++events == events_per_segment) { ++position; events = 0; }
    });
  require(position == block.end, "Incomplete compact event coverage " + block.file.string());
}

struct Weighted
{
  long long raw = 0;
  double sum = 0, sum2 = 0;

  void add(long long n, double w)
  {
    raw += n; sum += n * w; sum2 += n * w * w;
  }
  double neff() const { return sum2 > 0 ? sum * sum / sum2 : 0; }
};
struct WeightedArea
{
  Weighted exposure;
  double area = 0;
};
struct Totals
{
  std::map<AreaKey, WeightedArea> areas;
  std::map<ResponseKey, Weighted> response;
  std::map<CountKey, std::array<Weighted, 6>> v0;

  void accumulate(const Raw &raw, double w)
  {
    for (const auto &[key, entry] : raw.areas)
    {
      auto &total = areas[key];
      total.exposure.add(entry.events, w);
      total.area += entry.area * w;
    }
    for (const auto &[key, entry] : raw.response) response[key].add(entry, w);
    for (const auto &[key, entry] : raw.v0)
      for (std::size_t i = 0; i < entry.counts.size(); ++i)
        v0[key][i].add(entry.counts[i], w);
  }
};

std::string number(double value)
{
  return std::isfinite(value) ? lfmc::number(value) : "";
}

double divide(double numerator, double denominator)
{
  return denominator > 0 && std::isfinite(numerator) ? numerator / denominator : std::numeric_limits<double>::quiet_NaN();
}

void publish_events(const fs::path &out, const std::array<Totals, 3> &weighted)
{
  std::vector<Row> area, response;
  for (std::size_t i = 0; i < folds.size(); ++i)
  {
    const auto &fold = folds[i];
    for (const auto &[key, entry] : weighted[i].areas)
    {
      const auto &[cut, level, band, eta] = key;
      const auto &count = entry.exposure;
      const auto mean = divide(entry.area, count.sum);
      area.push_back({{"sample","nominal"},{"fold",fold},{"jet",jet_group(cut)},{"level",level},{"eta_band",band},
          {"scope",eta<0?"band":"signed_eta_bin"},{"eta_low",eta<0?"":number((eta-11)*.1)},
          {"eta_high",eta<0?"":number((eta-10)*.1)},{"raw",std::to_string(count.raw)},
          {"sumw",number(count.sum)},{"sumw2",number(count.sum2)},{"neff",number(count.neff())},
          {"weighted_jc_area",number(entry.area)},{"mean_jc_area",number(mean)},
          {"mean_visible_fraction",number(mean/(pi*radius*radius))}});
    }
    for (const auto &[key, entry] : weighted[i].response)
    {
      const auto &[cut, tstate, tband, tbin, rstate, rband, rbin, association] = key;
      const auto [tlo,thi] = jet_bounds(tbin);
      const auto [rlo,rhi] = jet_bounds(rbin);
      response.push_back({{"sample","nominal"},{"fold",fold},{"jet",jet_group(cut)},
          {"truth_state",tstate},{"truth_band",tband},{"truth_jet_bin",std::to_string(tbin)},
          {"truth_jet_low",tlo},{"truth_jet_high",thi},{"reco_state",rstate},{"reco_band",rband},
          {"reco_jet_bin",std::to_string(rbin)},{"reco_jet_low",rlo},{"reco_jet_high",rhi},
          {"association",association},{"raw",std::to_string(entry.raw)},{"sumw",number(entry.sum)},
          {"sumw2",number(entry.sum2)},{"neff",number(entry.neff())}});
    }
  }
  lfmc::write_csv((out/"edge_exposure.csv").string(),
      {"sample","fold","jet","level","eta_band","scope","eta_low","eta_high","raw","sumw","sumw2","neff",
       "weighted_jc_area","mean_jc_area","mean_visible_fraction"}, area);
  lfmc::write_csv((out/"edge_jet_response.csv").string(),
      {"sample","fold","jet","truth_state","truth_band","truth_jet_bin","truth_jet_low","truth_jet_high",
       "reco_state","reco_band","reco_jet_bin","reco_jet_low","reco_jet_high","association","raw","sumw","sumw2","neff"}, response);
}

struct Closure
{
  double train_truth = 0, train_selected = 0;
  double test_truth = 0, test_reco = 0, charged_xi = 0, neutral_xi = 0, other = 0, unknown = 0;
  double correction = NAN, corrected = NAN;
};

Closure closure(const Totals &train, const Totals &test, const CountKey &key)
{
  const auto lookup = [&](const Totals &source) {
    const auto found = source.v0.find(key);
    return found == source.v0.end() ? std::array<Weighted,6>{} : found->second;
  };
  const auto a = lookup(train), b = lookup(test);
  Closure result;
  result.train_truth = a[0].sum;
  result.train_selected = a[1].sum + a[2].sum + a[3].sum;
  result.test_truth = b[0].sum;
  result.test_reco = b[1].sum;
  result.charged_xi = b[2].sum;
  result.neutral_xi = b[3].sum;
  result.other = b[4].sum;
  result.unknown = b[5].sum;
  if (a[0].sum > 0 && a[1].sum > 0)
    result.correction = divide(result.train_truth, result.train_selected);
  result.corrected = result.correction * (result.test_reco + result.charged_xi + result.neutral_xi);
  return result;
}

Closure subtract_pc(const Closure &jc, const Closure &pc)
{
  Closure out;
  out.train_truth = jc.train_truth - pc.train_truth / 2;
  out.train_selected = jc.train_selected - pc.train_selected / 2;
  out.test_truth = jc.test_truth - pc.test_truth / 2;
  out.test_reco = jc.test_reco - pc.test_reco / 2;
  out.charged_xi = jc.charged_xi - pc.charged_xi / 2;
  out.neutral_xi = jc.neutral_xi - pc.neutral_xi / 2;
  out.other = jc.other - pc.other / 2;
  out.unknown = jc.unknown - pc.unknown / 2;
  out.corrected = jc.corrected - pc.corrected / 2;
  return out;
}

void publish_closure(const fs::path &out, const Totals &train, const Totals &test)
{
  std::vector<Row> rows;
  const auto &edges = lambda_ks_jet::v0_pt_edges;
  for (const int cut : thresholds)
    for (const auto &band : bands)
      for (const auto &particle : species)
        for (int bin = 0; bin + 1 < static_cast<int>(edges.size()); ++bin)
        {
          auto append = [&](const std::string &cone, const Closure &r) {
            const auto ratio = divide(r.corrected, r.test_truth);
            rows.push_back({{"sample","nominal"},{"fold","test"},{"jet",jet_group(cut)},{"eta_band",band},
                {"region",cone},{"species",particle},{"bin",std::to_string(bin)},
                {"low",number(edges[bin])},{"high",number(edges[bin+1])},
                {"T_train",number(r.train_truth)},{"R_plus_Xi_train",number(r.train_selected)},
                {"correction_train",number(r.correction)},{"T",number(r.test_truth)},
                {"R",number(r.test_reco)},{"XiCharged",number(r.charged_xi)},{"XiNeutral",number(r.neutral_xi)},
                {"Other",number(r.other)},{"Unknown",number(r.unknown)},
                {"R_plus_Xi",number(r.test_reco+r.charged_xi+r.neutral_xi)},{"corrected",number(r.corrected)},
                {"closure",number(ratio)},{"status",std::isfinite(ratio)?"ok":
                    (r.test_truth<=0?"nonpositive_test_truth":"missing_train_correction")}});
          };
          std::map<std::string, Closure> by_cone;
          for (const auto &cone : cones)
          {
            auto result = closure(train,test,{cut,band,cone,particle,bin});
            append(cone,result);
            by_cone.emplace(cone,result);
          }
          append("JC-PC/2",subtract_pc(by_cone.at("JC"),by_cone.at("PC")));
        }
  lfmc::write_csv((out/"edge_matched_closure.csv").string(),
      {"sample","fold","jet","eta_band","region","species","bin","low","high","T_train","R_plus_Xi_train",
       "correction_train","T","R","XiCharged","XiNeutral","Other","Unknown","R_plus_Xi","corrected","closure","status"}, rows);
}
} // namespace

int main(int argc, char **argv)
try
{
  if (argc < 5 || argc > 7)
  {
    std::cerr << "Usage: edge_check MC_ROOT_DIR MERGE_SNAPSHOT OUT_DIR RUN29_TSV [MATCH_TAG] [MIN_WEIGHT]\n";
    return 2;
  }
  const fs::path root(argv[1]), out(argv[3]);
  const std::string snapshot(argv[2]), match = argc >= 6 ? argv[5] : snapshot + "_eta07_z10";
  const double min_weight = argc == 7 ? lfmc::as_double(argv[6]) : 15;
  for (const auto &tag : {snapshot, match})
    require(!tag.empty() && tag.find_first_not_of("ABCDEFGHIJKLMNOPQRSTUVWXYZabcdefghijklmnopqrstuvwxyz0123456789_-") ==
                std::string::npos, "Invalid merge or match snapshot name");
  require(std::isfinite(min_weight) && min_weight >= 0, "Invalid matching weight");

  const auto config = read_config(argv[4]);
  std::array<Totals,3> weighted;
  std::vector<Row> weights;
  for (const auto &sample : samples)
  {
    const auto ids = read_segments(root/sample/"merge"/snapshot/"segment_list.txt");
    const auto inputs = read_blocks(root/sample/"match"/match,ids);
    if (ids.empty()) continue;
    std::array<Raw,2> raw;
    for (const auto &block : inputs) scan(block,ids,sample,config.at(sample),min_weight,raw);
    require(raw[0].input > 0 && raw[1].input > 0, "Both independent folds are required for " + sample);
    const auto total = raw[0].input+raw[1].input;
    require(total == static_cast<long long>(ids.size())*events_per_segment, "Wrong total exposure for " + sample);
    const double sigma = config.at(sample).sigma, pooled_weight = sigma/total;
    for (std::size_t i=0;i<raw.size();++i)
    {
      const double w = 1./lfmc::file_exposure(argv[4]).at({sample,folds[i]}).lumi;
      weighted[i].accumulate(raw[i],w);
      weighted[2].accumulate(raw[i],pooled_weight);
      weights.push_back({{"source_sample",sample},{"fold",folds[i]},{"input_events",std::to_string(raw[i].input)},
                        {"sliced_events",std::to_string(raw[i].kept)},{"weight_pb",number(w)}});
    }
    weights.push_back({{"source_sample",sample},{"fold","all"},{"input_events",std::to_string(total)},
                      {"sliced_events",std::to_string(raw[0].kept+raw[1].kept)},{"weight_pb",number(pooled_weight)}});
    std::cout << sample << " edge check, " << total << " input events\n";
  }
  require(!weights.empty(), "No nominal compact matched inputs");
  fs::create_directories(out);
  publish_events(out,weighted);
  publish_closure(out,weighted[0],weighted[1]);
  lfmc::write_csv((out/"edge_weights.csv").string(),
      {"source_sample","fold","input_events","sliced_events","weight_pb"},weights);
  std::cout << "Wrote edge comparison tables to " << out << '\n';
}
catch (const std::exception &error)
{
  std::cerr << "Edge check failed: " << error.what() << '\n';
  return 1;
}
