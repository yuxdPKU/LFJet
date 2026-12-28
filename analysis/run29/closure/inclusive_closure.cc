#include "../mc/exposure.h"
// Standalone ROOT program. Compile this source alone, with ROOT, RooFit and RooFitCore.
// Usage: inclusive_closure MC_ROOT_DIR SNAPSHOT BINS_CSV OUT_DIR RUN29_TSV [MIN_NEFF]
#include "fit_mass.C"

#include "../feed_down/origin.h"
#include "../selection_efficiency/selection.h"

#include <TBranch.h>
#include <TDirectory.h>
#include <TFile.h>
#include <TNamed.h>
#include <TParameter.h>
#include <TTree.h>
#include <TTreeReader.h>
#include <TTreeReaderValue.h>
#include <TUUID.h>

#include <fstream>
#include <regex>
#include <sstream>
#include <utility>
#include <vector>

namespace inclusive_mc
{
namespace fs = std::filesystem;
using namespace lfmc;
using namespace lfmc::mass_fit_detail;
constexpr int exposure = 1000;
const std::array<std::string, 4> samples{"MB", "Jet10GeV", "Jet12GeV", "Jet20GeV"};
const std::array<std::string, 3> species_names{"Kshort", "Lambda", "LambdaBar"};

void require(bool ok, const std::string &message)
{
  if (!ok) throw std::runtime_error(message);
}

struct Sample
{
  double sigma, lo, hi;
};

std::map<std::string, Sample> config(const fs::path &path)
{
  std::ifstream file(path);
  require(bool(file), "Cannot open " + path.string());
  std::map<std::string, Sample> result;
  std::set<std::string> seen;
  for (std::string line; std::getline(file, line);)
  {
    std::istringstream in(line);
    std::string name, sigma, lo, hi, cap, select, extra;
    if (!(in >> name) || name[0] == '#') continue;
    require(bool(in >> sigma >> lo >> hi >> cap >> select) && !(in >> extra) && seen.insert(name).second,
            "Malformed or duplicate sample configuration: " + line);
    Sample s{as_double(sigma), as_double(lo), as_double(hi)};
    require(std::find(samples.begin(), samples.end(), name) != samples.end() && select == "1" &&
                std::isfinite(s.sigma) && s.sigma > 0 && std::isfinite(s.lo) && s.lo >= 0 && s.hi > s.lo,
            "Invalid nominal sample configuration: " + line);
    result.emplace(name, s);
  }
  require(file.eof() && result.size() == samples.size(), "Incomplete nominal sample configuration");
  double edge = 0;
  for (const auto &name : samples)
  {
    require(result.at(name).lo == edge, "Nominal stitching windows have a gap or overlap");
    edge = result.at(name).hi;
  }
  return result;
}

std::vector<int> read_ids(const fs::path &path)
{
  require(fs::is_regular_file(fs::symlink_status(path)), "Missing snapshot segment list " + path.string());
  std::ifstream file(path);
  std::vector<int> result;
  for (std::string line; std::getline(file, line);)
  {
    require(line.size() == 6 && line.find_first_not_of("0123456789") == std::string::npos,
            "Invalid original segment ID in " + path.string());
    const int id = as_int(line);
    require(result.empty() || id > result.back(), "Unordered or duplicate segment IDs");
    result.push_back(id);
  }
  require(file.eof(), "Unreadable segment list " + path.string());
  return result;
}

struct Block
{
  fs::path file;
  std::size_t first, end;
};

std::vector<Block> blocks(const fs::path &folder, const std::vector<int> &ids)
{
  if (!fs::exists(folder))
  {
    require(ids.empty(), "Missing compact snapshot folder " + folder.string());
    return {};
  }
  const std::regex pattern("matched_([0-9]{6})_([0-9]{6})[.]root");
  const auto index = [&](int id) {
    const auto it = std::lower_bound(ids.begin(), ids.end(), id);
    require(it != ids.end() && *it == id, "Compact file endpoints are outside the frozen segment list");
    return static_cast<std::size_t>(it - ids.begin());
  };
  std::vector<Block> result;
  for (const auto &entry : fs::directory_iterator(folder))
  {
    if (entry.path().extension() != ".root") continue;
    const auto name = entry.path().filename().string();
    std::smatch match;
    require(std::regex_match(name, match, pattern) && fs::is_regular_file(entry.symlink_status()),
            "Unexpected compact file " + name);
    result.push_back({entry.path(), index(as_int(match[1])), index(as_int(match[2])) + 1});
  }
  std::sort(result.begin(), result.end(), [](const auto &a, const auto &b) { return a.first < b.first; });
  std::size_t covered = 0;
  for (const auto &block : result)
  {
    require(block.first == covered && block.end > block.first, "Missing or overlapping compact blocks");
    covered = block.end;
  }
  require(covered == ids.size(), "Frozen segment coverage differs from the compact snapshot");
  return result;
}

std::unique_ptr<TFile> open(const fs::path &path)
{
  TDirectory::TContext restore;
  std::unique_ptr<TFile> result(TFile::Open(path.c_str(), "READ"));
  require(result && !result->IsZombie() && !result->TestBit(TFile::kRecovered), "Cannot read " + path.string());
  return result;
}

std::string metadata(TFile &file, const char *key)
{
  const auto *item = file.Get<TNamed>(key);
  require(item && *item->GetTitle(), std::string("Missing ") + key + " in " + file.GetName());
  return item->GetTitle();
}

TTree &tree(TFile &file, const char *name)
{
  auto *result = file.Get<TTree>(name);
  require(result, std::string("Missing ") + name + " in " + file.GetName());
  return *result;
}

template <class T>
TTreeReaderValue<T> bind(TTreeReader &reader, const char *name)
{
  const auto *branch = reader.GetTree()->GetBranch(name);
  require(branch && branch->GetEntries() == reader.GetTree()->GetEntries(),
          std::string("Missing or truncated branch ") + name);
  return TTreeReaderValue<T>(reader, name);
}

struct Range
{
  Long64_t first, size;
};

struct OSInput
{
  std::unique_ptr<TFile> file;
  TTree *decays;
  std::vector<Range> ranges;

  OSInput(const fs::path &path, const std::string &sample, const std::vector<int> &ids, std::string &digest)
      : file(open(path)), decays(file->Get<TTree>("DecayTree"))
  {
    require(metadata(*file, "LFJetSample") == sample, "Wrong merged OS sample " + path.string());
    const auto code = metadata(*file, "LFJetCode");
    if (digest.empty()) digest = code;
    require(digest == code, "Mixed production digests across inclusive input");
    require(decays || !file->GetKey("DecayTree"), "Merged DecayTree has the wrong object type");
    const Long64_t available = decays ? decays->GetEntries() : 0;
    if (decays) decays->SetCacheSize(16 * 1024 * 1024);

    auto &index = tree(*file, "LFJetSegments");
    require(index.GetEntries() == static_cast<Long64_t>(ids.size()), "Wrong merged OS index size");
    TTreeReader r(&index);
    auto seg = bind<Int_t>(r, "segment"), events = bind<Int_t>(r, "events");
    auto first = bind<Long64_t>(r, "first_DecayTree"), size = bind<Long64_t>(r, "count_DecayTree");
    Long64_t next = 0;
    for (const int expected : ids)
    {
      require(r.Next() && *seg == expected && *events == exposure && *first == next &&
                  *first <= available && *size >= 0 && *size <= available - *first,
              "Merged OS ranges or IDs disagree with the snapshot");
      ranges.push_back({*first, *size});
      next += *size;
    }
    require(next == available && !r.Next() && r.GetEntryStatus() == TTreeReader::kEntryBeyondEnd,
            "Merged OS index does not cover all candidate rows");
  }
};

using EventFlags = std::map<int, bool>;
using Raw = std::map<Key, std::map<int, long long>>;

void scan_os(const OSInput &input, std::size_t index, int expected_segment, bool kshort,
             const EventFlags &selected, Raw &raw)
{
  const auto range = input.ranges.at(index);
  if (!range.size) return;
  TTreeReader reader(input.decays);
  auto run = bind<Int_t>(reader, "runNumber"), event = bind<Int_t>(reader, "eventNumber");
  auto segment = bind<Int_t>(reader, "segment");
  auto bc1 = bind<Int_t>(reader, "track_1_bunch_crossing"), bc2 = bind<Int_t>(reader, "track_2_bunch_crossing");
  auto mvtx1 = bind<UInt_t>(reader, "track_1_MVTX_nHits"), mvtx2 = bind<UInt_t>(reader, "track_2_MVTX_nHits");
  auto intt1 = bind<UInt_t>(reader, "track_1_INTT_nHits"), intt2 = bind<UInt_t>(reader, "track_2_INTT_nHits");
  auto primary_z=bind<Float_t>(reader, "primary_vertex_z");
  auto mass = bind<Float_t>(reader, kshort ? "K_S0_mass" : "Lambda0_mass");
  auto pt = bind<Float_t>(reader, kshort ? "K_S0_pT" : "Lambda0_pT");
  auto eta = bind<Float_t>(reader, kshort ? "K_S0_pseudorapidity" : "Lambda0_pseudorapidity");
  auto phi = bind<Float_t>(reader, kshort ? "K_S0_phi" : "Lambda0_phi");
  std::optional<TTreeReaderValue<Int_t>> pdg1, pdg2;
  if (!kshort)
  {
    for (const auto *name : {"track_1_PDG_ID", "track_2_PDG_ID"})
    {
      const auto *field = input.decays->GetBranch(name);
      require(field && field->GetEntries() == input.decays->GetEntries(), std::string("Missing or truncated ") + name);
    }
    pdg1.emplace(reader, "track_1_PDG_ID");
    pdg2.emplace(reader, "track_2_PDG_ID");
  }
  require(reader.SetEntriesRange(range.first, range.first + range.size) == TTreeReader::kEntryValid,
          "Cannot set merged OS range for original segment " + std::to_string(expected_segment));
  Long64_t read = 0;
  while (reader.Next())
  {
    ++read;
    const auto flag = selected.find(*event);
    if (*run != 29 || *segment != expected_segment || flag == selected.end())
      throw std::runtime_error("Unjoined merged OS candidate in original segment " + std::to_string(expected_segment));
    if (!flag->second || !lfmc::in_vertex_window(*primary_z) || *bc1 != 0 || *bc2 != 0 || !*mvtx1 || !*mvtx2 || !*intt1 || !*intt2 ||
        !std::isfinite(*phi) || !(std::abs(*eta) < lambda_ks_jet::v0_eta_acceptance))
      continue;
    const int v0_bin = lambda_ks_jet::v0_pt_bin(*pt);
    if (v0_bin < 0) continue;
    int pdg = 310;
    if (!kshort)
    {
      const auto sign = lambda_ks_jet::identify_species(**pdg1, **pdg2);
      if (sign == lambda_ks_jet::Combined) throw std::runtime_error("Lambda OS candidate without a unique proton prong");
      pdg = sign == lambda_ks_jet::Lambda ? 3122 : -3122;
    }
    const int mass_bin = lfmc::fit_mass_bin(pdg, *mass);
    if (mass_bin >= 0)
      ++raw[{lfmc::species(pdg), "Inclusive", "all", v0_bin}][mass_bin];
  }
  require(read == range.size && reader.GetEntryStatus() == TTreeReader::kEntryBeyondEnd,
          "Incomplete merged OS candidate read");
}

struct Scan
{
  long long train_events = 0, test_events = 0, sliced_test_events = 0;
  Raw raw;
};

Scan scan_sample(const fs::path &merged, const std::vector<Block> &compact, const std::vector<int> &ids,
                 const std::string &name, const Sample &s, std::string &digest, std::optional<double> &threshold)
{
  OSInput ks(merged / "all_pipi_reco_29.root", name, ids, digest);
  OSInput lambda(merged / "all_ppi_reco_29.root", name, ids, digest);
  Scan result;
  for (const auto &block : compact)
  {
    auto file = open(block.file);
    const auto *schema = file->Get<TParameter<int>>("lfmc_match_version");
    const auto *min_weight = file->Get<TParameter<double>>("lfmc_match_min_weight");
    require(schema && schema->GetVal() == lfmc::vertex_schema && metadata(*file,"lfmc_match_selection")==lfmc::match_selection && min_weight && std::isfinite(min_weight->GetVal()) &&
                min_weight->GetVal() >= 0 && metadata(*file, "lfmc_match_sample") == name &&
                metadata(*file, "lfmc_match_digest") == digest, "Compact provenance differs from merged OS");
    if (!threshold) threshold = min_weight->GetVal();
    require(*threshold == min_weight->GetVal(), "Mixed compact matching thresholds");
    auto &events = tree(*file, "match_events");
    require(events.GetEntries() == static_cast<Long64_t>(block.end - block.first) * exposure,
            "Wrong compact match_events exposure");
    events.SetCacheSize(8 * 1024 * 1024);
    TTreeReader reader(&events);
    auto run = bind<Int_t>(reader, "run"), segment = bind<Int_t>(reader, "segment"), event = bind<Int_t>(reader, "event");
    auto leading = bind<Double_t>(reader, "lead_truth_pt");
    for (auto pos = block.first; pos < block.end; ++pos)
    {
      const int id = ids[pos];
      const bool test = id % 2;
      EventFlags flags;
      int previous = -1;
      for (int i = 0; i < exposure; ++i)
      {
        if (!reader.Next() || *run != 29 || *segment != id || *event <= previous ||
            !std::isfinite(*leading) || *leading < 0)
          throw std::runtime_error("Invalid match_events identity or leading jet in original segment " + std::to_string(id));
        previous = *event;
        if (test)
        {
          const bool keep = *leading >= s.lo && *leading < s.hi;
          flags.emplace(*event, keep);
          result.sliced_test_events += keep;
        }
      }
      if (test)
      {
        result.test_events += exposure;
        scan_os(ks, pos, id, true, flags, result.raw);
        scan_os(lambda, pos, id, false, flags, result.raw);
      }
      else result.train_events += exposure;
    }
    require(!reader.Next() && reader.GetEntryStatus() == TTreeReader::kEntryBeyondEnd,
            "Incomplete compact match_events read");
  }
  return result;
}

using WeightRows = std::map<std::pair<std::string, std::string>, Row>;

WeightRows load_weights(const fs::path &path)
{
  WeightRows result;
  if (!fs::exists(path)) return result;
  for (const auto &row : read_csv(path.string(), {"sample", "fold", "events", "weight_pb", "sigma_pb", "low", "high"}))
    require(result.emplace(std::make_pair(row.at("sample"), row.at("fold")), row).second,
            "Duplicate sample/fold input weight row");
  require(!result.empty(), "Empty snapshot weights.csv");
  return result;
}

void validate_weights(const WeightRows &weights, const Sample &config, const std::string &sample, const Scan &scan)
{
  if (weights.empty()) return;
  for (const auto &fold : {"train", "test", "all"})
  {
    const long long exposure = std::string(fold) == "train" ? scan.train_events :
                               std::string(fold) == "test" ? scan.test_events : scan.train_events + scan.test_events;
    const auto found = weights.find({sample, fold});
    require(found != weights.end() && raw_count(found->second.at("events")) == exposure,
            "Existing weights.csv exposure differs from the frozen snapshot: " + sample + "/" + fold);
    const auto &row = found->second;
    require((std::string(fold)!="all" || std::abs(finite_number(row.at("sigma_pb"))/config.sigma-1.)<1.e-11) && as_double(row.at("low")) == config.lo &&
                as_double(row.at("high")) == config.hi &&
                std::abs(finite_number(row.at("weight_pb")) / (finite_number(row.at("sigma_pb")) / exposure) - 1.0) < 1.e-9,
            "Existing weights.csv normalization differs from current stitching");
  }
}

std::pair<std::string, Factors> load_inclusive_factors(const fs::path &path)
{
  Fields required{"sample", "fold", "species", "region", "jet", "bin", "low", "high", "correction"};
  required.insert(required.end(), counts.begin(), counts.end());
  Factors result;
  std::string sample;
  for (const auto &row : read_csv(path.string(), required))
  {
    const auto &label = row.at("sample"), &fold = row.at("fold"), &name = row.at("species");
    if ((label != "preview" && label != "nominal") || (fold != "train" && fold != "test") ||
        row.at("region") != "Inclusive" || row.at("jet") != "all")
      continue;
    if (sample.empty()) sample = label;
    require(sample == label, "Inclusive bins.csv mixes preview and nominal rows");
    const int bin = as_int(row.at("bin"));
    require(models.count(name) && bin >= 0 && bin + 1 < static_cast<int>(lambda_ks_jet::v0_pt_edges.size()),
            "Invalid inclusive species or V0 bin");
    Factor f{finite_number(row.at("low")), finite_number(row.at("high")), {}, {}};
    require(f.low == lambda_ks_jet::v0_pt_edges[bin] && f.high == lambda_ks_jet::v0_pt_edges[bin + 1],
            "Inclusive factor edges differ from analysis V0 bins");
    for (std::size_t i = 0; i < counts.size(); ++i)
    {
      // Closure tests the published fiducial window, not extrapolation to all eta.
      const bool fid=std::string(counts[i])=="T" && row.count("neff_A");
      f.values[i] = finite_number(row.at(fid ? "A" : counts[i]));
      require(f.values[i] >= 0, "Negative inclusive " + counts[i] + " count");
    }
    const auto &correction = row.at("correction");
    if (!correction.empty())
    {
      const double value = as_double(correction);
      if (std::isfinite(value) && value > 0) f.correction = value;
    }
    require(result.emplace(std::make_pair(fold, Key{name, "Inclusive", "all", bin}), f).second,
            "Duplicate inclusive fold/bin");
  }
  for (const auto &name : species_names)
    for (int bin = 0; bin + 1 < static_cast<int>(lambda_ks_jet::v0_pt_edges.size()); ++bin)
      for (const auto *fold : {"train", "test"})
        require(result.count({fold, Key{name, "Inclusive", "all", bin}}), "Missing inclusive train/test factor row");
  return {sample, std::move(result)};
}

using Spectra = std::map<Key, Spectrum>;

void add_ratio_rows(std::vector<Row> &rows, const std::string &sample, const char *method)
{
  std::map<std::pair<int, std::string>, const Row *> lookup;
  for (const auto &row : rows) lookup[{as_int(row.at("bin")), row.at("species")}] = &row;
  std::vector<Row> results;
  for (int bin = 0; bin + 1 < static_cast<int>(lambda_ks_jet::v0_pt_edges.size()); ++bin)
  {
    const auto &ks = *lookup.at({bin, "Kshort"});
    const auto &lambda = *lookup.at({bin, "Lambda"});
    const auto &bar = *lookup.at({bin, "LambdaBar"});
    for (const bool sum : {true, false})
    {
      auto row = identifiers({sum ? "LambdaSum_over_2Ks" : "Lambda_over_LambdaBar", "Inclusive", "all", bin}, sample);
      copy_edges(row, ks);
      for (const auto *field : {"T", "corrected_signal"})
      {
        const auto l = value(lambda, field), b = value(bar, field), k = value(ks, field);
        if (!sum) assign(row, field, divide(l, b));
        else if (l && b && k) assign(row, field, divide(*l + *b, 2 * *k));
      }
      add_diagnostics(row);
      row["fit_state"] = row.at("closure_status") == "ok" ? "ok" : "insufficient";
      row["closure_method"] = method;
      results.push_back(std::move(row));
    }
  }
  rows.insert(rows.end(), results.begin(), results.end());
}

void publish(const fs::path &out, const std::string &sample, const Factors &factors,
             const Spectra &spectra, const std::vector<Row> &qa, double min_neff)
{
  gROOT->SetBatch(true);
  RooMsgService::instance().setGlobalKillBelow(RooFit::WARNING);
  std::vector<Row> matched, fitted, masses;
  for (const auto &[fold_key, truth] : factors)
  {
    const auto &[fold, key] = fold_key;
    if (fold != "test") continue;
    const auto &[species, region, jet, bin] = key;
    const double selected = truth.values[1] + truth.values[2] + truth.values[3];
    auto raw_closure = complete_region(key, {{"signal", number(selected)}, {"fit_state", "matched_counts"}}, factors, sample);
    raw_closure["closure_method"] = "matched_counts";
    matched.push_back(std::move(raw_closure));
    const auto found = spectra.find(key);
    const Spectrum empty;
    const auto &spectrum = found == spectra.end() ? empty : found->second;
    const auto &model = models.at(species);
    Row fit;
    try { fit = fit_spectrum(spectrum, model, min_neff); }
    catch (const std::exception &error)
    {
      std::cerr << "Inclusive fit " << label(key) << ": " << error.what() << '\n';
      fit["fit_state"] = "fit_exception";
    }
    auto fit_closure = complete_region(key, std::move(fit), factors, sample);
    fit_closure["closure_method"] = "mass_fit";
    fitted.push_back(std::move(fit_closure));
    const double width = (model.high - model.low) / nbins;
    for (const auto &[m, data] : spectrum)
      masses.push_back({{"sample", sample}, {"fold", "test"}, {"species", species}, {"region", region}, {"jet", jet},
                        {"bin", std::to_string(bin)}, {"mass_bin", std::to_string(m)},
                        {"low", number(model.low + m * width)}, {"high", number(model.low + (m + 1) * width)},
                        {"sumw", number(data.sumw)}, {"sumw2", number(data.sumw2)}, {"raw", std::to_string(data.raw)}});
  }
  add_ratio_rows(matched, sample, "matched_counts");
  add_ratio_rows(fitted, sample, "mass_fit");
  auto columns = output_fields;
  columns.erase(std::remove(columns.begin(), columns.end(), "pc_scale"), columns.end());
  columns.push_back("closure_method");
  write_csv((out / "inclusive_mass.csv").string(),
            {"sample", "fold", "species", "region", "jet", "bin", "mass_bin", "low", "high", "sumw", "sumw2", "raw"}, masses);
  write_csv((out / "inclusive_matched_closure.csv").string(), columns, matched);
  write_csv((out / "inclusive_fit_closure.csv").string(), columns, fitted);
  write_csv((out / "inclusive_closure_qa.csv").string(),
            {"sample", "source", "segments", "train_events", "test_events", "sliced_test_events", "weight_pb"}, qa);
}
}  // namespace inclusive_mc

int main(int argc, char **argv)
try
{
  using namespace inclusive_mc;
  if (argc != 6 && argc != 7)
  {
    std::cerr << "Usage: inclusive_closure MC_ROOT_DIR SNAPSHOT BINS_CSV OUT_DIR RUN29_TSV [MIN_NEFF]\n";
    return 2;
  }
  const fs::path root = argv[1], bins = argv[3], out = argv[4];
  const std::string snapshot = argv[2];
  require(!snapshot.empty() &&
              snapshot.find_first_not_of("ABCDEFGHIJKLMNOPQRSTUVWXYZabcdefghijklmnopqrstuvwxyz0123456789_-") == std::string::npos,
          "Invalid snapshot name");
  const double min_neff = argc == 7 ? finite_number(argv[6]) : 100.0;
  require(min_neff > 0, "Minimum effective entries must be positive");
  const auto [label, factors] = load_inclusive_factors(bins);
  const auto weights = load_weights(bins.parent_path() / "weights.csv");
  Spectra spectra;
  std::vector<Row> qa;
  std::string digest;
  std::optional<double> threshold;
  for (const auto &[name, cfg] : config(argv[5]))
  {
    const auto merged = root / name / "merge" / snapshot;
    const auto ids = read_ids(merged / "segment_list.txt");
    const auto compact = blocks(root / name / "match" / (snapshot + "_eta07_z10"), ids);
    if (ids.empty())
    {
      require(!weights.count({name, "all"}), "Existing weights.csv contains a sample absent from the frozen list");
      continue;
    }
    auto result = scan_sample(merged, compact, ids, name, cfg, digest, threshold);
    require(result.train_events > 0 && result.test_events > 0,
            "No independent train and holdout exposure for " + name);
    validate_weights(weights, cfg, name, result);
    const double weight = finite_number(weights.at({name,"test"}).at("weight_pb"));
    for (const auto &[key, bins] : result.raw)
      for (const auto &[index, raw] : bins)
      {
        auto &sum = spectra[key][index];
        sum.sumw += raw * weight;
        sum.sumw2 += raw * weight * weight;
        sum.raw += raw;
      }
    qa.push_back({{"sample", label}, {"source", name}, {"segments", std::to_string(ids.size())},
                  {"train_events", std::to_string(result.train_events)}, {"test_events", std::to_string(result.test_events)},
                  {"sliced_test_events", std::to_string(result.sliced_test_events)}, {"weight_pb", number(weight)}});
    std::cout << "Read " << name << ", " << result.test_events << " holdout events and "
              << result.sliced_test_events << " in the truth stitch interval" << std::endl;
  }
  require(!qa.empty(), "No nominal samples in the snapshot");
  publish(out, label, factors, spectra, qa, min_neff);
  std::cout << "Wrote inclusive matched and mass-fit closure to " << out << '\n';
}
catch (const std::exception &error)
{
  std::cerr << "Inclusive closure failed: " << error.what() << '\n';
  return 1;
}
