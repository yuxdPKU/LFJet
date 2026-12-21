#include "campaign.h"
#include "manifest.h"

#include <algorithm>
#include <array>
#include <cmath>
#include <cstdlib>
#include <fstream>
#include <iostream>
#include <iterator>
#include <map>
#include <stdexcept>
#include <string>
#include <utility>
#include <vector>

namespace
{
using namespace lfmc;

const std::map<std::string, std::pair<int, double>> campaign{
    {"MB", {20000, 2098.5}}, {"Jet5GeV", {10000, 13.878}}, {"Jet8GeV", {10000, 1.3013}},
    {"Jet12GeV", {10000, 0.14903}}, {"Jet20GeV", {10000, 0.0062623}}};
const std::array<std::string, 3> species{"Kshort", "Lambda", "LambdaBar"};
const std::array<std::pair<std::string, int>, 4> regions{{{"JC", 4}, {"PC", 2}, {"PC+", 1}, {"PC-", 1}}};
constexpr int events_per_segment = 1000;

void require(bool ok, const std::string &message)
{
  if (!ok)
    throw std::runtime_error(message);
}

void expect_close(double actual, double expected, const std::string &label)
{
  require(std::isfinite(actual) && std::abs(actual - expected) <= 1e-9 * std::max(1.0, std::abs(expected)),
          label + ": expected " + number(expected) + ", got " + number(actual));
}

struct WorkDirectory
{
  fs::path path;

  WorkDirectory()
  {
    auto pattern = (fs::temp_directory_path() / "lfjet-test-tables-XXXXXX").string();
    const char *result = mkdtemp(pattern.data());
    require(result != nullptr, "Could not create a temporary directory for the table tests");
    path = result;
  }

  ~WorkDirectory()
  {
    std::error_code cleanup;
    fs::remove_all(path, cleanup);
  }
};

void test_segment_bounds(const fs::path &work, const fs::path &executable, const fs::path &config)
{
  const auto plan = planned_segments();
  require(plan.size() == campaign.size(), "Unexpected sample count in the Run 28 plan");
  ScanOptions options;
  options.manifest = work / "segments.tsv";
  options.work = work / "scan";
  options.config = config;
  options.executable = executable;
  options.merge_only = true;
  int total = 0;
  {
    std::ofstream list(options.manifest);
    for (const auto &[sample, parameters] : campaign)
    {
      const int segments = parameters.first;
      require(plan.at(sample) == segments, "Incorrect segment count for " + sample);
      total += segments;
      const int last = segments - 1;
      const auto path = work / sample / std::to_string(1000000 + last).substr(1);
      list << sample << '\t' << last << '\t' << events_per_segment << '\t'
           << path.string() << '\t' << expected_code << '\n';
    }
    require(bool(list), "Could not write test segment manifest");
  }
  require(total == 60000, "Expected a 60,000-segment Run 28 plan");

  // The last planned segment for each sample passes the input bounds check.
  // Merge-only then stops on the deliberately absent cached scan.
  bool reached_cache = false;
  try
  {
    run(options);
  }
  catch (const std::exception &error)
  {
    const std::string reason(error.what());
    require(reason.rfind("Missing cache ", 0) == 0,
            "Expected a cache miss after accepting the last planned segments: " + reason);
    reached_cache = true;
  }
  require(reached_cache, "Unexpected cached scan in an empty test directory");
  {
    std::ofstream list(options.manifest);
    list << "Jet5GeV\t10000\t1000\t" << (work / "Jet5GeV" / "010000").string() << '\t' << expected_code << '\n';
    require(bool(list), "Could not write out-of-range segment fixture");
  }
  try
  {
    run(options);
    throw std::runtime_error("Accepted a segment beyond the approved Jet5 range");
  }
  catch (const std::exception &error)
  {
    const std::string reason(error.what());
    require(reason.find("Duplicate or invalid segment Jet5GeV/10000") != std::string::npos,
            "Unexpected out-of-range segment result: " + reason);
  }
}

Raw make_counts()
{
  Raw raw;
  for (const auto &[sample, parameters] : campaign)
    for (const std::string fold : {"train", "test"})
    {
      const long long exposure = parameters.first * events_per_segment / 2;
      auto &counts = raw[{sample, fold}];
      counts["Q,input"] = exposure;
      counts["Q,kept"] = exposure / 2;
      counts["L,6"] = exposure / 10;
      counts["D,Lambda,Primary,JC,pt5_10,0,PC+,pt10_inf,1"] = exposure / 100;
      for (const auto &[region, multiplicity] : regions)
        for (std::size_t i = 0; i < species.size(); ++i)
        {
          const auto key = "B," + lfmc::index(species[i], region, "pt5_inf", 0);
          const long long truth = exposure * multiplicity * (i + 1);
          const long long reco = truth / (sample == "MB" ? 2 : 4);
          counts[key + "T"] = truth;
          counts[key + "Covered"] = truth;
          counts[key + "A"] = 3 * truth / 4;
          counts[key + "Pair"] = 3 * truth / 4;
          counts[key + "M"] = truth / 2;
          counts[key + "K"] = truth / 4;
          counts[key + "F"] = 3 * truth / 8;
          counts[key + "Same"] = truth / 8;
          counts[key + "R"] = reco;
          counts[key + "XiCharged"] = i ? reco / 2 : 0;
          counts[key + "XiNeutral"] = i ? reco / 4 : 0;
          counts[key + "Other"] = i ? reco / 4 : 0;
          counts[key + "Unknown"] = i ? reco / 8 : 0;
          counts[key + "T_XiCharged"] = i ? truth / 4 : 0;
          counts[key + "T_XiNeutral"] = i ? truth / 4 : 0;
        }
      for (const auto &[key, count] : counts)
        raw[{sample, "all"}][key] += count;
    }
  return raw;
}

void check_removed_columns(const fs::path &directory)
{
  for (const std::string table : {"bins.csv", "tracking_efficiency.csv", "geometric_acceptance.csv",
                                 "selection_efficiency.csv", "feed_down.csv", "factors.csv"})
  {
    std::ifstream input(directory / table);
    Fields header;
    require(bool(input) && read_record(input, header), "Missing " + table);
    for (const std::string field : {"B", "S", "BC0", "Si", "bc0", "silicon",
                                    "sumw2_B", "sumw2_S", "sumw2_BC0", "sumw2_Si"})
      require(std::find(header.begin(), header.end(), field) == header.end(), table + " still exports " + field);
  }
}

bool is_nominal_test_bin(const Row &row)
{
  return row.at("sample") == "nominal" && row.at("fold") == "test" &&
         row.at("jet") == "pt5_inf" && row.at("bin") == "0";
}

void check_tables(const fs::path &directory, const Samples &config)
{
  const auto rows = [&](const char *table) { return read_csv((directory / table).string()); };
  std::size_t weight_rows = 0;
  for (const auto &row : rows("weights.csv"))
  {
    const auto &name = row.at("sample");
    const auto &[segments, weight] = campaign.at(name);
    const int folds = row.at("fold") == "all" ? 1 : 2;
    const int expected = events_per_segment * segments / folds;
    require(as_int(row.at("events")) == expected, "Wrong listed exposure for " + name);
    expect_close(as_double(row.at("weight_pb")), weight * folds, name + " event weight");
    expect_close(as_double(row.at("weight_pb")) * expected, config.at(name).sigma, name + " full cross section");
    require(row.at("nominal") == (name == "Jet8GeV" ? "0" : "1"), "Wrong Jet8 nominal setting");
    ++weight_rows;
  }
  require(weight_rows == 3 * campaign.size(), "Missing exposure rows");

  double sigma = 0;
  for (const auto &[sample, setting] : config)
    if (sample != "Jet8GeV")
      sigma += setting.sigma;
  const double selected = (sigma + config.at("MB").sigma) / 4;

  std::size_t factor_rows = 0;
  for (const auto &row : rows("factors.csv"))
  {
    if (!is_nominal_test_bin(row))
      continue;
    const auto found = std::find(species.begin(), species.end(), row.at("species"));
    require(found != species.end(), "Invalid species in factors");
    const int scale = std::distance(species.begin(), found) + 1;
    const int multiplicity = row.at("region") == "JC" ? 4 : 2;
    const double xi_factor = scale == 1 ? 1.0 : 1.75;
    expect_close(as_double(row.at("T")), sigma * multiplicity * scale, "Nominal truth count and Jet8 exclusion");
    expect_close(as_double(row.at("R")), selected * multiplicity * scale, "Nominal reco count");
    expect_close(as_double(row.at("correction")), sigma / (selected * xi_factor), "Feed-down correction");
    expect_close(as_double(row.at("xi_fraction")), scale == 1 ? 0.0 : 3.0 / 7.0, "Reco Xi fraction");
    ++factor_rows;
  }
  require(factor_rows == 6, "Missing populated factor rows");

  std::size_t bins = 0;
  for (const auto &row : rows("bins.csv"))
  {
    if (!is_nominal_test_bin(row))
      continue;
    expect_close(as_double(row.at("acceptance")), 0.75, "A/T");
    expect_close(as_double(row.at("tracking")), 2.0 / 3.0, "M/A");
    expect_close(as_double(row.at("selection")), 0.5, "K/M");
    expect_close(as_double(row.at("inside_efficiency")), 0.25, "K/T");
    expect_close(as_double(row.at("efficiency")), 0.375, "F/T");
    expect_close(as_double(row.at("same_efficiency")), 0.125, "Same/T");
    expect_close(as_double(row.at("outside_acceptance")), as_double(row.at("T")) / 8, "F minus K");
    const bool kaon = row.at("species") == "Kshort";
    expect_close(as_double(row.at("xi_truth_fraction")), kaon ? 0.0 : 1.0 / 3.0, "Truth Xi fraction");
    expect_close(as_double(row.at("unresolved_fraction")), kaon ? 0.0 : 3.0 / 17.0, "Unresolved fraction");
    const double product = as_double(row.at("acceptance")) * as_double(row.at("tracking")) * as_double(row.at("selection"));
    expect_close(product, as_double(row.at("inside_efficiency")), "Nested efficiency product");
    ++bins;
  }
  require(bins == 12, "Missing populated efficiency rows");

  std::size_t closures = 0;
  for (const auto &row : rows("closure.csv"))
  {
    if (!is_nominal_test_bin(row))
      continue;
    require(row.at("status") == "ok", "Populated closure bin did not report ok");
    expect_close(as_double(row.at("closure")), 1, "Independent train/test closure");
    if (row.at("species") == "Lambda" && row.at("region") == "JC-UE")
      expect_close(as_double(row.at("truth")), 6 * sigma, "Lambda JC minus PC/2");
    if (row.at("species") == "LambdaSum_over_2Ks")
      expect_close(as_double(row.at("truth")), 2.5, "Nontrivial Lambda sum/Kshort ratio");
    if (row.at("species") == "Lambda_over_LambdaBar")
      expect_close(as_double(row.at("truth")), 2.0 / 3.0, "Nontrivial Lambda/anti-Lambda ratio");
    ++closures;
  }
  require(closures == 17, "Missing region or ratio closure rows");

  std::size_t transitions = 0;
  for (const auto &row : rows("response.csv"))
    if (row.at("sample") == "nominal" && row.at("fold") == "test")
    {
      require(row.at("truth_region") == "JC" && row.at("truth_jet") == "pt5_10" && row.at("truth_bin") == "0" &&
              row.at("reco_region") == "PC+" && row.at("reco_jet") == "pt10_inf" && row.at("reco_bin") == "1",
              "Wrong migration axes");
      expect_close(as_double(row.at("sumw")), sigma / 100, "Migration normalization");
      ++transitions;
    }
  require(transitions == 1, "Missing migration");
  check_removed_columns(directory);
}
}  // namespace

int main(int argc, char **argv)
{
  try
  {
    require(argc == 1, "Run test_tables without options from mc/");
    const auto config_path = fs::absolute("run28.tsv");
    std::ifstream input(config_path);
    require(bool(input), "Cannot open " + config_path.string());
    const std::string text((std::istreambuf_iterator<char>(input)), std::istreambuf_iterator<char>());
    const auto config = read_samples(text);
    const WorkDirectory work;
    test_segment_bounds(work.path, fs::absolute(argv[0]), config_path);
    summarize(work.path, make_counts(), config, "nominal");
    check_tables(work.path, config);
    std::cout << "PASS 60k plan, full weights, Jet8 isolation, nested efficiencies, migration, feed-down and closure\n";
    return 0;
  }
  catch (const std::exception &error)
  {
    std::cerr << "Run 28 table test failed: " << error.what() << '\n';
    return 1;
  }
}
