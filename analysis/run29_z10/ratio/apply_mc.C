// Apply the selected Run 29 factors to the existing silicon-match fit summaries.
#include "../include/lfjet_csv.h"

#include <TFile.h>
#include <TNamed.h>
#include <TParameter.h>
#include <TTree.h>
#include <TTreeReader.h>
#include <TTreeReaderValue.h>

#include <algorithm>
#include <array>
#include <cmath>
#include <filesystem>
#include <iostream>
#include <limits>
#include <map>
#include <set>
#include <stdexcept>
#include <string>
#include <tuple>
#include <utility>
#include <vector>

namespace lfmc_apply
{
using lfmc::Row;
const std::vector<std::string> jet_groups{"pt5_inf", "pt5_10", "pt10_inf"};
const std::array<std::string, 3> species_names{"Kshort", "Lambda", "LambdaBar"};
const std::array<std::string, 2> regions{"JC", "PC"};
const std::array<std::string, 2> directories{"in_jet", "out_of_jet"};
const std::vector<std::string> factor_fields{"T", "R", "XiCharged", "XiNeutral", "Other", "Unknown",
                                              "correction", "neff_T", "neff_R"};
const std::vector<std::string> region_fields{"fit_ok", "fit_state", "fit_status", "raw_yield", "raw_fit_error",
                                              "primary_status", "primary_factor", "primary", "primary_fit_error",
                                              "feed_down", "feed_down_fit_error",
                                              "mc_status", "mc_correction", "mc_xi_fraction", "corrected",
                                              "corrected_fit_error"};
const std::array<std::string, 2> ratios{"LambdaSumOver2Kshort", "LambdaOverLambdaBar"};
const std::array<std::string, 4> stages{"raw", "primary", "feed_down", "ue_subtracted"};
constexpr double pc_scale = 0.5;
constexpr double undefined = std::numeric_limits<double>::quiet_NaN();

using Edges = std::pair<double, double>;
using FactorKey = std::tuple<std::string, int, std::string, std::string>;

struct Factor
{
  Edges edges;
  std::map<std::string, double> values;
};
using Factors = std::map<FactorKey, Factor>;

struct Yield
{
  double value = undefined;
  double error = undefined;

  bool valid() const { return std::isfinite(value) && std::isfinite(error); }
};

struct FitBin
{
  Edges edges;
  bool ok;
  std::string state;
  Yield signal;
};

std::string cell(double value)
{
  return std::isfinite(value) ? lfmc::number(value) : "";
}

double factor_value(const std::string &value)
{
  try
  {
    return lfmc::as_double(value);
  }
  catch (const std::exception &)
  {
    return undefined;
  }
}

Edges require_edges(double low, double high, const std::string &source)
{
  if (!std::isfinite(low) || !std::isfinite(high) || high <= low)
    throw std::runtime_error("Invalid pT interval in " + source);
  return {low, high};
}

bool same_edges(const Edges &first, const Edges &second)
{
  return std::abs(first.first - second.first) <= 1e-8 && std::abs(first.second - second.second) <= 1e-8;
}

Factors read_factors(const std::string &path, const std::vector<std::string> &groups, const std::string &sample)
{
  std::vector<std::string> required{"sample", "fold", "species", "region", "jet", "bin", "low", "high"};
  required.insert(required.end(), factor_fields.begin(), factor_fields.end());
  Factors result;
  std::set<std::string> found;
  for (const auto &row : lfmc::read_csv(path, required))
  {
    const auto &jet = row.at("jet");
    if (row.at("sample") != sample || row.at("fold") != "all" ||
        std::find(groups.begin(), groups.end(), jet) == groups.end())
      continue;
    const auto &species = row.at("species");
    const auto &region = row.at("region");
    if (std::find(species_names.begin(), species_names.end(), species) == species_names.end() ||
        std::find(regions.begin(), regions.end(), region) == regions.end())
      throw std::runtime_error("Unexpected species or region in " + path);
    const int bin = lfmc::as_int(row.at("bin"));
    if (bin < 0)
      throw std::runtime_error("Negative factor bin in " + path);
    Factor factor{require_edges(lfmc::as_double(row.at("low")), lfmc::as_double(row.at("high")), path), {}};
    for (const auto &name : factor_fields)
      factor.values.emplace(name, factor_value(row.at(name)));
    if (!result.emplace(FactorKey{jet, bin, species, region}, std::move(factor)).second)
      throw std::runtime_error("Duplicate factor bin in " + path);
    found.insert(jet);
  }
  for (const auto &group : groups)
    if (!found.count(group))
      throw std::runtime_error(path + " lacks " + sample + "/all factors for " + group +
                               ". Use --preliminary explicitly for combined preview tables.");
  return result;
}

Row read_metadata(TFile &file)
{
  Row input;
  for (const auto *key : {"input_runs", "jet_radius", "jet_selection", "region_selection",
                         "control_region", "signal_yield_range", "pv_selection"})
  {
    const auto *entry = file.Get<TNamed>(key);
    if (!entry || std::string(entry->GetTitle()).find_first_not_of(" \r\n\t") == std::string::npos)
      throw std::runtime_error(std::string(file.GetName()) + " lacks fit metadata " + key);
    input.emplace(key, entry->GetTitle());
  }
  for (const auto *key : {"pc_radius", "ue_area_scale"})
  {
    const auto *entry = file.Get<TParameter<double>>(key);
    if (!entry || !std::isfinite(entry->GetVal()))
      throw std::runtime_error(std::string(file.GetName()) + " lacks valid fit metadata " + key);
    input.emplace(key, lfmc::number(entry->GetVal()));
  }
  if (lfmc::as_double(input.at("jet_radius")) != 0.4 || input.at("control_region") != "perpendicular_cones" ||
      lfmc::as_double(input.at("pc_radius")) != 0.4 ||
      std::abs(lfmc::as_double(input.at("ue_area_scale")) - pc_scale) > 1e-12)
    throw std::runtime_error(std::string(file.GetName()) + " must use R04 jets and two equal-area perpendicular cones");
  if (input.at("pv_selection")!="abs(primary_vertex_z)<=10" ||
      input.at("region_selection").find("abs(primary_vertex_z)<=10")==std::string::npos ||
      input.at("region_selection").find("abs(eta_jet)<=0.7")==std::string::npos ||
      input.at("region_selection").find("abs(eta_V0)<1.1")==std::string::npos)
    throw std::runtime_error("Fit does not satisfy the nominal jet and V0 fiducial definition");
  if (input.at("signal_yield_range") != "full_fit_range")
    throw std::runtime_error(std::string(file.GetName()) + " must store explicitly marked full_fit_range yields");
  return input;
}

std::vector<FitBin> read_fit_tree(TFile &file, const std::string &name)
{
  auto *tree = file.Get<TTree>(name.c_str());
  const auto source = std::string(file.GetName()) + ":" + name;
  if (!tree || tree->GetEntries() <= 0)
    throw std::runtime_error("Missing or empty fit tree " + source);
  for (const auto *branch : {"pt_low", "pt_high", "fit_ok", "state", "N_signal", "N_signal_error"})
    if (!tree->GetBranch(branch))
      throw std::runtime_error(source + " lacks fit branch " + branch);

  TTreeReader reader(tree);
  TTreeReaderValue<double> low(reader, "pt_low"), high(reader, "pt_high");
  TTreeReaderValue<double> signal(reader, "N_signal"), error(reader, "N_signal_error");
  TTreeReaderValue<Bool_t> ok(reader, "fit_ok");
  TTreeReaderValue<std::string> state(reader, "state");
  std::vector<FitBin> bins;
  while (reader.Next())
  {
    const auto edges = require_edges(*low, *high, source);
    if (!bins.empty() && edges.first + 1e-8 < bins.back().edges.second)
      throw std::runtime_error("Overlapping or unordered pT bins in " + source);
    bins.push_back({edges, bool(*ok), *state, {*signal, *error}});
  }
  if (bins.size() != static_cast<std::size_t>(tree->GetEntries()))
    throw std::runtime_error("Incomplete fit-tree read in " + source);
  return bins;
}

struct Correction
{
  double factor;
  double xi_fraction;
  const char *status;
};

Correction correction(const Factor *factor)
{
  if (!factor)
    return {undefined, undefined, "missing_factor"};
  const auto &values = factor->values;
  for (const auto *name : {"T", "R", "XiCharged", "XiNeutral", "Other", "Unknown"})
    if (!std::isfinite(values.at(name)) || values.at(name) < 0)
      return {undefined, undefined, "invalid_mc_counts"};
  const double truth = values.at("T"), reco = values.at("R");
  const double xi = values.at("XiCharged") + values.at("XiNeutral"), denominator = reco + xi;
  if (!std::isfinite(denominator) || denominator <= 0)
    return {undefined, undefined, "invalid_mc_denominator"};
  const double fraction = xi / denominator;
  if (reco <= 0)
    return {undefined, fraction, "no_primary_reco"};
  if (truth <= 0)
    return {undefined, fraction, "nonpositive_mc_truth"};
  const double computed = truth / denominator, recorded = values.at("correction");
  if (!std::isfinite(computed) || computed <= 0 || !std::isfinite(recorded) || recorded <= 0 ||
      std::abs(computed - recorded) > 3e-5 * std::max(computed, recorded))
    return {undefined, fraction, "inconsistent_mc_correction"};
  return {computed, fraction, values.at("Other") > 0 || values.at("Unknown") > 0 ? "unresolved_mc_origins" : "ok"};
}

Yield scaled_yield(const Yield &signal, double scale)
{
  if (!signal.valid() || !std::isfinite(scale))
    return {};
  const Yield result{scale * signal.value, scale * signal.error};
  return result.valid() ? result : Yield{};
}

struct RegionYields
{
  Yield raw, primary, feed_down, corrected;
};

void write_yield(Row &row, const std::string &name, const Yield &yield)
{
  row[name] = cell(yield.value);
  row[name + "_fit_error"] = cell(yield.error);
}

RegionYields region_yields(Row &row, const std::string &prefix, const FitBin &fit, const Factor *factor, double br)
{
  const bool usable = fit.ok && fit.state == "ok" && fit.signal.valid() && fit.signal.value >= 0 && fit.signal.error >= 0;
  const Yield raw = usable ? fit.signal : Yield{};
  double primary_factor = undefined;
  const char *primary_status = "missing_factor";
  if (factor)
  {
    const double truth = factor->values.at("T"), reco = factor->values.at("R");
    if (std::isfinite(truth) && std::isfinite(reco) && truth > 0. && reco > 0.)
      primary_factor = truth / reco;
    primary_status = std::isfinite(primary_factor) && primary_factor > 0. ? "ok" : "no_primary_mc_support";
  }
  const auto mc = correction(factor);
  const auto primary = scaled_yield(raw, primary_factor > 0. ? primary_factor : undefined);
  const auto feed_down = scaled_yield(raw, mc.factor);
  const auto corrected = scaled_yield(raw, mc.factor / br);
  const auto status = usable && std::isfinite(mc.factor) && !corrected.valid() ? "nonfinite_corrected_yield" : mc.status;
  row[prefix + "_fit_ok"] = fit.ok ? "True" : "False";
  row[prefix + "_fit_state"] = fit.state;
  row[prefix + "_fit_status"] = usable ? "ok" : "invalid_fit";
  row[prefix + "_raw_yield"] = cell(fit.signal.value);
  row[prefix + "_raw_fit_error"] = cell(fit.signal.error);
  row[prefix + "_primary_status"] = primary_status;
  row[prefix + "_primary_factor"] = cell(primary_factor);
  write_yield(row, prefix + "_primary", primary);
  write_yield(row, prefix + "_feed_down", feed_down);
  row[prefix + "_mc_status"] = status;
  row[prefix + "_mc_correction"] = cell(mc.factor);
  row[prefix + "_mc_xi_fraction"] = cell(mc.xi_fraction);
  write_yield(row, prefix + "_corrected", corrected);
  for (const auto &name : factor_fields)
    if (name != "correction")
      row[prefix + "_mc_" + name] = factor ? cell(factor->values.at(name)) : "";
  return {raw, primary, feed_down, corrected};
}

Yield combine(const Yield &first, const Yield &second, double scale = 1)
{
  if (!first.valid() || !second.valid())
    return {};
  const Yield result{first.value + scale * second.value, std::hypot(first.error, scale * second.error)};
  return result.valid() ? result : Yield{};
}

void write_ratio(Row &row, const std::string &name, const Yield &numerator, const Yield &denominator, double scale = 1)
{
  Yield result;
  const char *status;
  if (!numerator.valid() || !denominator.valid())
    status = "invalid_input_yield";
  else if (denominator.value <= 0)
    status = "nonpositive_ratio_denominator";
  else
  {
    const double bottom = scale * denominator.value;
    const double value = numerator.value / bottom;
    const double error = std::hypot(numerator.error / bottom, value * (scale * denominator.error / bottom));
    const Yield candidate{value, error};
    if (candidate.valid())
      result = candidate;
    status = result.valid() ? "ok" : "nonfinite_ratio";
  }
  write_yield(row, name, result);
  row[name + "_status"] = status;
}

void write_stage(Row &row, const std::string &prefix, const std::array<Yield, 3> &yields)
{
  for (std::size_t i = 0; i < species_names.size(); ++i)
    write_yield(row, prefix + species_names[i], yields[i]);
  const auto lambdas = combine(yields[1], yields[2]);
  write_yield(row, prefix + "LambdaPlusLambdaBar", lambdas);
  write_ratio(row, prefix + ratios[0], lambdas, yields[0], 2.);
  write_ratio(row, prefix + ratios[1], yields[1], yields[2]);
}

std::vector<std::string> output_fields()
{
  std::vector<std::string> fields{
      "jet", "bin", "pt_low", "pt_high", "category", "sample", "fold", "signal_yield_range", "input_runs",
      "jet_selection", "region_selection", "output_scope", "uncertainty", "pc_area_scale", "br_ks", "br_lambda",
      "stage_scope"};
  for (const auto &species : species_names)
  {
    for (const auto &region : regions)
    {
      const auto prefix = species + "_" + region + "_";
      for (const auto &field : region_fields)
        fields.push_back(prefix + field);
      for (const auto &field : factor_fields)
        if (field != "correction")
          fields.push_back(prefix + "mc_" + field);
    }
    fields.push_back(species);
    fields.push_back(species + "_fit_error");
  }
  fields.insert(fields.end(), {"LambdaPlusLambdaBar", "LambdaPlusLambdaBar_fit_error"});
  for (const auto &ratio : ratios)
    fields.insert(fields.end(), {ratio, ratio + "_fit_error", ratio + "_status"});
  for (const auto &stage : stages)
  {
    const auto prefix = stage + "_";
    for (const auto &species : species_names)
      fields.insert(fields.end(), {prefix + species, prefix + species + "_fit_error"});
    fields.insert(fields.end(), {prefix + "LambdaPlusLambdaBar", prefix + "LambdaPlusLambdaBar_fit_error"});
    for (const auto &ratio : ratios)
      fields.insert(fields.end(), {prefix + ratio, prefix + ratio + "_fit_error", prefix + ratio + "_status"});
  }
  return fields;
}
}  // namespace lfmc_apply

void apply_mc(const char *ks_fits, const char *lambda_fits, const char *factors, const char *output,
              double br_ks, double br_lambda, const char *jet_group = "pt5_inf", bool preliminary = false)
{
  using namespace lfmc_apply;
  if (!ks_fits || !lambda_fits || !factors || !output || !jet_group ||
      !*ks_fits || !*lambda_fits || !*factors || !*output)
    throw std::runtime_error("Missing apply_mc input or output path");
  if (!(0 < br_ks && br_ks <= 1 && 0 < br_lambda && br_lambda <= 1))
    throw std::runtime_error("Provide both branching fractions in (0, 1]");
  for (const auto *input : {ks_fits, lambda_fits, factors})
    if (std::filesystem::weakly_canonical(output) == std::filesystem::weakly_canonical(input))
      throw std::runtime_error("The output must differ from the input files");

  const std::string requested(jet_group);
  if (requested != "all" && std::find(jet_groups.begin(), jet_groups.end(), requested) == jet_groups.end())
    throw std::runtime_error("Invalid jet group " + requested);
  const auto groups = requested == "all" ? jet_groups : std::vector<std::string>{requested};
  const std::string sample = preliminary ? "preview" : "nominal";
  const auto counts = read_factors(factors, groups, sample);

  TFile ks_file(ks_fits, "READ"), lambda_file(lambda_fits, "READ");
  if (ks_file.IsZombie() || lambda_file.IsZombie() ||
      ks_file.TestBit(TFile::kRecovered) || lambda_file.TestBit(TFile::kRecovered))
    throw std::runtime_error("Invalid or recovered fit input");
  const auto metadata = read_metadata(ks_file);
  const auto lambda_metadata = read_metadata(lambda_file);
  for (const auto &[field, value] : metadata)
    if (value != lambda_metadata.at(field))
      throw std::runtime_error("Kshort and Lambda fit metadata differ in " + field);

  std::vector<Row> rows;
  std::map<std::string, std::size_t> fit_bin_counts;
  for (const auto &jet : groups)
  {
    std::array<std::array<std::vector<FitBin>, 2>, 3> fit;
    for (std::size_t species = 0; species < species_names.size(); ++species)
      for (std::size_t region = 0; region < regions.size(); ++region)
      {
        std::string path = directories[region] + "/match/";
        if (jet != "pt5_inf")
          path += jet + "/";
        if (species != 0)
          path += species_names[species] + "/";
        fit[species][region] = read_fit_tree(species == 0 ? ks_file : lambda_file, path + "fit_summary");
        if (fit[species][region].size() != fit[0][0].size())
          throw std::runtime_error("Fit bin counts differ in " + jet + "/" + species_names[species] + "/" + regions[region]);
      }
    fit_bin_counts.emplace(jet, fit[0][0].size());

    for (std::size_t index = 0; index < fit[0][0].size(); ++index)
    {
      const auto edges = fit[0][0][index].edges;
      Row row{{"jet", jet}, {"bin", std::to_string(index)}, {"pt_low", cell(edges.first)}, {"pt_high", cell(edges.second)},
              {"category", "match"}, {"sample", sample}, {"fold", "all"},
              {"signal_yield_range", metadata.at("signal_yield_range")}, {"input_runs", metadata.at("input_runs")},
              {"jet_selection", metadata.at("jet_selection")}, {"region_selection", metadata.at("region_selection")},
              {"output_scope", preliminary ? "preliminary_preview" : "conditional_recorded_truth_decay"},
              {"stage_scope", "recorded_charged_decay_no_br_division"}, {"uncertainty", "fit_only_uncorrelated"},
              {"pc_area_scale", cell(pc_scale)}, {"br_ks", cell(br_ks)}, {"br_lambda", cell(br_lambda)}};
      std::array<Yield, 3> raw, primary, feed_down, ue_subtracted, br_restored;
      for (std::size_t species = 0; species < species_names.size(); ++species)
      {
        const auto &name = species_names[species];
        std::array<RegionYields, 2> yields;
        for (std::size_t region = 0; region < regions.size(); ++region)
        {
          const auto &label = regions[region];
          const auto location = jet + "/" + name + "/" + label + "/" + std::to_string(index);
          const auto &bin = fit[species][region][index];
          const auto factor = counts.find({jet, static_cast<int>(index), name, label});
          if (!same_edges(edges, bin.edges))
            throw std::runtime_error("Fit pT edges disagree for " + location);
          if (factor != counts.end() && !same_edges(edges, factor->second.edges))
            throw std::runtime_error("Fit and factor pT edges disagree for " + location);
          yields[region] = region_yields(row, name + "_" + label, bin,
                                          factor == counts.end() ? nullptr : &factor->second,
                                          species == 0 ? br_ks : br_lambda);
        }
        const auto &jc = yields[0], &pc = yields[1];
        raw[species] = jc.raw;
        primary[species] = jc.primary;
        feed_down[species] = jc.feed_down;
        ue_subtracted[species] = combine(jc.feed_down, pc.feed_down, -pc_scale);
        br_restored[species] = combine(jc.corrected, pc.corrected, -pc_scale);
      }
      write_stage(row, "", br_restored);
      write_stage(row, "raw_", raw);
      write_stage(row, "primary_", primary);
      write_stage(row, "feed_down_", feed_down);
      write_stage(row, "ue_subtracted_", ue_subtracted);
      rows.push_back(std::move(row));
    }
  }

  for (const auto &[key, factor] : counts)
  {
    const auto &[jet, index, species, region] = key;
    if (static_cast<std::size_t>(index) >= fit_bin_counts.at(jet))
      throw std::runtime_error("Factor bin has no corresponding fit bin in " + jet + "/" + species + "/" + region);
  }
  lfmc::write_csv(output, output_fields(), rows);
  const auto valid = std::count_if(rows.begin(), rows.end(), [](const Row &row)
                                  { return row.at("LambdaSumOver2Kshort_status") == "ok"; });
  std::cout << "Wrote " << rows.size() << ' ' << sample << " bins to " << output << " with " << valid
            << " valid LambdaSumOver2Kshort values.\n";
}
