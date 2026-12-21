#include "../include/jet_mass_spectra.h"
#include "../include/lfjet_csv.h"

#include <RooAddPdf.h>
#include <RooArgList.h>
#include <RooBernstein.h>
#include <RooConstVar.h>
#include <RooDataHist.h>
#include <RooFit.h>
#include <RooFitResult.h>
#include <RooGaussian.h>
#include <RooMsgService.h>
#include <RooRealVar.h>
#include <TH1D.h>
#include <TROOT.h>

#include <algorithm>
#include <array>
#include <cmath>
#include <filesystem>
#include <iostream>
#include <limits>
#include <memory>
#include <optional>
#include <set>
#include <tuple>
#include <utility>

#ifdef __CLING__
R__LOAD_LIBRARY(libRooFitCore)
R__LOAD_LIBRARY(libRooFit)
#endif

namespace lfmc
{
namespace mass_fit_detail
{
constexpr int nbins = lambda_ks_jet::mass_bins;
constexpr double pc_scale = 0.5;
const std::array<std::string, 6> counts = {"T", "R", "XiCharged", "XiNeutral", "Other", "Unknown"};
const Fields output_fields = {
    "sample", "fold", "species", "region", "jet", "bin", "low", "high", "pc_scale",
    "fit_state", "fit_code", "cov_qual", "raw", "sumw", "sumw2", "neff", "chi2", "ndf",
    "signal", "signal_err", "background", "mean", "sigma", "T", "R", "XiCharged",
    "XiNeutral", "Other", "Unknown", "R_plus_Xi", "signal_over_R_plus_Xi",
    "correction", "corrected_signal", "corrected_over_T", "output_scope", "closure_status"};

struct Model
{
  double low;
  double high;
  double nominal;
  double sigma;
  double seed_low;
  double seed_high;
};

const Model lambda_model = {lambda_ks_jet::lambda_fit_mass_min, lambda_ks_jet::lambda_fit_mass_max, 1.1157, 0.002, 1.108, 1.120};
const std::map<std::string, Model> models = {
    {"Kshort", {lambda_ks_jet::ks_fit_mass_min, lambda_ks_jet::ks_fit_mass_max, 0.4976, 0.005, 0.470, 0.510}},
    {"Lambda", lambda_model}, {"LambdaBar", lambda_model}};

using Key = std::tuple<std::string, std::string, std::string, int>;

struct MassBin
{
  double sumw;
  double sumw2;
  long long raw;
};

using Spectrum = std::map<int, MassBin>;

struct Factor
{
  double low;
  double high;
  std::array<double, counts.size()> values;
  std::optional<double> correction;
};
using Factors = std::map<std::pair<std::string, Key>, Factor>;

std::string label(const Key &key)
{
  const auto &[species, region, jet, bin] = key;
  return species + "/" + region + "/" + jet + "/" + std::to_string(bin);
}

Key read_key(const Row &row)
{
  const auto &species = row.at("species");
  const auto &jet = row.at("jet");
  const int bin = as_int(row.at("bin"));
  if (!models.count(species) || (jet != "pt5_inf" && jet != "pt5_10" && jet != "pt10_inf"))
    throw std::invalid_argument("Unknown species or jet group: " + species + "/" + jet);
  if (bin < 0) throw std::invalid_argument("Negative V0 pT bin");
  return {species, row.at("region"), jet, bin};
}

double finite_number(const std::string &value)
{
  const double result = as_double(value);
  if (!std::isfinite(result)) throw std::invalid_argument("Nonfinite value: " + value);
  return result;
}

long long raw_count(const std::string &value)
{
  std::size_t end = 0;
  const long long result = std::stoll(value, &end);
  if (end != value.size()) throw std::invalid_argument("Invalid raw count: " + value);
  return result;
}

bool selected_region(const Row &row, const std::string &sample)
{
  const auto &region = row.at("region");
  return row.at("sample") == sample && (region == "JC" || region == "PC");
}

std::map<Key, Spectrum> load_spectra(const std::string &path, const std::string &sample)
{
  const Fields required = {"sample", "fold", "species", "region", "jet", "bin",
                           "mass_bin", "low", "high", "sumw", "sumw2", "raw"};
  std::map<Key, Spectrum> spectra;
  std::size_t record = 1;
  for (const auto &row : read_csv(path, required))
  {
    ++record;
    if (!selected_region(row, sample) || row.at("fold") != "test") continue;
    try
    {
      const auto key = read_key(row);
      const auto &model = models.at(std::get<0>(key));
      const int index = as_int(row.at("mass_bin"));
      auto &spectrum = spectra[key];
      if (index < 0 || index >= nbins || spectrum.count(index))
        throw std::invalid_argument("Invalid or duplicate mass bin " + std::to_string(index) + " for " + label(key));
      const double width = (model.high - model.low) / nbins;
      const double low = finite_number(row.at("low"));
      const double high = finite_number(row.at("high"));
      if (std::abs(low - (model.low + index * width)) > 1.e-6 ||
          std::abs(high - (model.low + (index + 1) * width)) > 1.e-6)
        throw std::invalid_argument("Unexpected mass bin edges for " + label(key) + ", bin " + std::to_string(index));
      const MassBin data = {finite_number(row.at("sumw")), finite_number(row.at("sumw2")), raw_count(row.at("raw"))};
      if (data.sumw < 0 || data.sumw2 < 0 || data.raw < 0 ||
          (data.sumw > 0) != (data.sumw2 > 0) || (data.sumw > 0 && data.raw == 0))
        throw std::invalid_argument("Inconsistent weighted counts in mass bin " + std::to_string(index));
      spectrum.emplace(index, data);
    }
    catch (const std::exception &error)
    {
      throw std::runtime_error(path + ":" + std::to_string(record) + ": " + error.what());
    }
  }
  return spectra;
}

Factors load_factors(const std::string &path, const std::string &sample)
{
  Fields required = {"sample", "fold", "species", "region", "jet", "bin", "low", "high", "correction"};
  required.insert(required.end(), counts.begin(), counts.end());
  Factors factors;
  std::size_t record = 1;
  for (const auto &row : read_csv(path, required))
  {
    ++record;
    const auto &fold = row.at("fold");
    if (!selected_region(row, sample) || (fold != "train" && fold != "test")) continue;
    try
    {
      const auto key = read_key(row);
      Factor factor = {finite_number(row.at("low")), finite_number(row.at("high")), {}, {}};
      std::transform(counts.begin(), counts.end(), factor.values.begin(),
                     [&](const std::string &name) { return finite_number(row.at(name)); });
      if (factor.low >= factor.high || *std::min_element(factor.values.begin(), factor.values.end()) < 0)
        throw std::invalid_argument("Invalid factor-bin edges or weighted counts");
      const auto &value = row.at("correction");
      const auto first = value.find_first_not_of(" \t\n\r\f\v");
      if (first != std::string::npos)
      {
        const auto last = value.find_last_not_of(" \t\n\r\f\v");
        const double correction = as_double(value.substr(first, last - first + 1));
        if (std::isfinite(correction) && correction > 0) factor.correction = correction;
      }
      if (!factors.emplace(std::make_pair(fold, key), factor).second)
        throw std::invalid_argument("Duplicate factor for " + fold + ", " + label(key));
    }
    catch (const std::exception &error)
    {
      throw std::runtime_error(path + ":" + std::to_string(record) + ": " + error.what());
    }
  }
  return factors;
}

std::pair<double, int> model_chi2(const Spectrum &spectrum, const Model &config, double signal,
                                  double background, double mean, double sigma, double b1, double b2)
{
  auto gaussian = [&](double x) { return std::erf((x - mean) / (std::sqrt(2.) * sigma)); };
  auto bernstein = [&](double x) {
    return x + (b1 - 1.) * x * x + (1. - 2. * b1 + b2) * x * x * x / 3.;
  };
  const double gaussian_norm = gaussian(config.high) - gaussian(config.low);
  const double bernstein_norm = bernstein(1.);
  const double width = (config.high - config.low) / nbins;
  double chi2 = 0.;
  int populated = 0;
  for (const auto &[index, data] : spectrum)
  {
    if (data.sumw2 <= 0.) continue;
    const double lo = config.low + index * width;
    const double hi = config.low + (index + 1) * width;
    const double signal_fraction = (gaussian(hi) - gaussian(lo)) / gaussian_norm;
    const double background_fraction =
        (bernstein(double(index + 1) / nbins) - bernstein(double(index) / nbins)) / bernstein_norm;
    const double residual = data.sumw - signal * signal_fraction - background * background_fraction;
    chi2 += residual * residual / data.sumw2;
    ++populated;
  }
  return {chi2, populated - 6};
}

Row fit_spectrum(const Spectrum &spectrum, const Model &config, double min_neff)
{
  long double total_sum = 0., variance_sum = 0.;
  long long raw = 0;
  for (const auto &[index, data] : spectrum)
  {
    total_sum += data.sumw;
    variance_sum += data.sumw2;
    if (data.raw > std::numeric_limits<long long>::max() - raw)
      throw std::overflow_error("Raw count exceeds supported range");
    raw += data.raw;
  }
  const double total = total_sum, variance = variance_sum;
  const double neff = variance ? total * total / variance : 0.;
  if (!std::isfinite(neff)) throw std::overflow_error("Effective statistics exceed supported range");
  Row result = {{"sumw", number(total)}, {"sumw2", number(variance)}, {"raw", std::to_string(raw)},
                {"neff", number(neff)}};
  auto &state = result["fit_state"];
  if (total == 0. || neff < min_neff)
  {
    state = total == 0. ? "empty_spectrum" : "low_statistics";
    return result;
  }

  // A common scaling sets the effective fit size. Restore the original
  // weighted signal and error after the fit.
  const double scale = variance / total;
  TH1D hist("mc_closure_hist", "Weighted all-OS MC candidates", nbins, config.low, config.high);
  hist.SetDirectory(nullptr);
  hist.Sumw2();
  for (const auto &[index, data] : spectrum)
  {
    hist.SetBinContent(index + 1, data.sumw / scale);
    hist.SetBinError(index + 1, std::sqrt(data.sumw2) / scale);
  }

  RooRealVar mass("mass", "V0 invariant mass", config.low, config.high, "GeV");
  mass.setBins(nbins);
  RooDataHist data_hist("data_os", "Weighted all-OS masses", RooArgList(mass), &hist);
  const double fit_width = config.high - config.low;
  const double bin_width = fit_width / nbins;
  const double sigma_low = bin_width / 5., sigma_high = fit_width / 4.;
  RooRealVar mean("mean", "Gaussian mean", config.nominal, config.low, config.high);
  RooRealVar sigma("sigma", "Gaussian width", config.sigma, sigma_low, sigma_high);
  RooGaussian signal_pdf("signal_pdf", "Gaussian signal", mass, mean, sigma);
  RooConstVar b0("b0", "First Bernstein coefficient", 1.);
  RooRealVar b1("b1", "Second Bernstein coefficient", 1., 0., 100.);
  RooRealVar b2("b2", "Third Bernstein coefficient", 1., 0., 100.);
  RooBernstein background_pdf("background_pdf", "Quadratic Bernstein", mass, RooArgList(b0, b1, b2));

  const double inner = hist.Integral(hist.FindFixBin(config.seed_low + 1.e-9),
                                     hist.FindFixBin(config.seed_high - 1.e-9));
  const double fraction = (config.seed_high - config.seed_low) / fit_width;
  const double seed = std::clamp(inner - (neff - inner) * fraction / (1. - fraction), 0.05 * neff, 0.9 * neff);
  RooRealVar signal("signal", "Signal yield in fit range", seed, 0., 2. * neff);
  RooRealVar background("background", "Background yield in fit range", neff - seed, 0., 2. * neff);
  RooAddPdf model("model", "Signal plus background", RooArgList(signal_pdf, background_pdf),
                  RooArgList(signal, background));
  int fit_code = -1, cov_qual = -1;
  bool success = false;
  for (const int strategy : {1, 2})
  {
    const std::unique_ptr<RooFitResult> fitted(model.fitTo(
        data_hist, RooFit::Extended(true), RooFit::Save(true), RooFit::SumW2Error(true),
        RooFit::IntegrateBins(1.e-4), RooFit::EvalBackend("legacy"), RooFit::Offset("bin"),
        RooFit::PrintLevel(-1), RooFit::Strategy(strategy)));
    fit_code = fitted ? fitted->status() : -1;
    cov_qual = fitted ? fitted->covQual() : -1;
    const bool normalized = std::abs(signal.getVal() + background.getVal() - neff) <= std::max(1., 1.e-3 * neff);
    if (fit_code == 0 && cov_qual == 3 && normalized)
    {
      success = true;
      break;
    }
  }
  result["fit_code"] = std::to_string(fit_code);
  result["cov_qual"] = std::to_string(cov_qual);
  if (!success)
  {
    state = fit_code == 0 && cov_qual == 3 ? "normalization_failed" : "bad_fit";
    return result;
  }

  const double sig = signal.getVal() * scale, sig_err = signal.getError() * scale;
  const double bg = background.getVal() * scale, mu = mean.getVal(), width = sigma.getVal();
  const std::array<double, 5> values = {sig, sig_err, bg, mu, width};
  if (!std::all_of(values.begin(), values.end(), [](double x) { return std::isfinite(x); }) || sig_err <= 0.)
  {
    state = "invalid_yield";
    return result;
  }
  if (sig <= 1.e-6 * total || std::min(mu - config.low, config.high - mu) <= bin_width ||
      width <= sigma_low * 1.001 || width >= sigma_high * 0.999)
  {
    state = "parameter_boundary";
    return result;
  }
  const auto [chi2, ndf] = model_chi2(spectrum, config, sig, bg, mu, width, b1.getVal(), b2.getVal());
  result["chi2"] = number(chi2);
  result["ndf"] = std::to_string(ndf);
  if (ndf > 0 && chi2 / ndf > 3.)
  {
    state = "poor_fit";
    return result;
  }
  state = "ok";
  result["signal"] = number(sig);
  result["signal_err"] = number(sig_err);
  result["background"] = number(bg);
  result["mean"] = number(mu);
  result["sigma"] = number(width);
  return result;
}

std::optional<double> value(const Row &row, const std::string &field)
{
  const auto found = row.find(field);
  if (found == row.end() || found->second.empty()) return std::nullopt;
  return as_double(found->second);
}

void assign(Row &row, const std::string &field, std::optional<double> x)
{
  if (x) row[field] = number(*x);
}

std::optional<double> divide(std::optional<double> numerator, std::optional<double> denominator)
{
  if (numerator && denominator && *denominator > 0.)
  {
    const double ratio = *numerator / *denominator;
    if (std::isfinite(ratio)) return ratio;
  }
  return std::nullopt;
}

void add_diagnostics(Row &row)
{
  assign(row, "signal_over_R_plus_Xi", divide(value(row, "signal"), value(row, "R_plus_Xi")));
  assign(row, "corrected_over_T", divide(value(row, "corrected_signal"), value(row, "T")));
  const auto truth = value(row, "T");
  if (row.count("corrected_over_T")) row["closure_status"] = "ok";
  else if (!truth) row["closure_status"] = "missing_truth";
  else if (*truth <= 0.) row["closure_status"] = "nonpositive_truth";
  else if (!row.count("corrected_signal")) row["closure_status"] = "missing_corrected_signal";
  else row["closure_status"] = "nonfinite_closure";
}

Row identifiers(const Key &key, const std::string &sample)
{
  const auto &[species, region, jet, bin] = key;
  return {{"sample", sample}, {"fold", "test"}, {"species", species}, {"region", region},
          {"jet", jet}, {"bin", std::to_string(bin)},
          {"output_scope", sample == "preview" ? "preliminary_preview" : "nominal"}};
}

void copy_edges(Row &target, const Row &source)
{
  for (const auto &field : {"low", "high"})
  {
    const auto found = source.find(field);
    if (found != source.end()) target[field] = found->second;
  }
}

Row complete_region(const Key &key, Row row, const Factors &factors, const std::string &sample)
{
  row.merge(identifiers(key, sample));
  const auto train = factors.find({"train", key});
  const auto test = factors.find({"test", key});
  if (train != factors.end() && test != factors.end() &&
      (train->second.low != test->second.low || train->second.high != test->second.high))
    throw std::invalid_argument("Train and test bin edges disagree for " + label(key));
  const auto edges = test != factors.end() ? test : train;
  if (edges != factors.end())
  {
    row["low"] = number(edges->second.low);
    row["high"] = number(edges->second.high);
  }
  if (test != factors.end())
  {
    const auto &values = test->second.values;
    for (std::size_t i = 0; i < counts.size(); ++i) row[counts[i]] = number(values[i]);
    row["R_plus_Xi"] = number(values[1] + values[2] + values[3]);
  }
  if (train != factors.end() && train->second.correction)
  {
    const double correction = *train->second.correction;
    const auto &counts = train->second.values;
    const auto calculated = divide(counts[0], counts[1] + counts[2] + counts[3]);
    if (counts[0] > 0. && counts[1] > 0. && calculated &&
        std::abs(correction - *calculated) <= 3.e-5 * std::max(correction, *calculated))
    {
      row["correction"] = number(correction);
      const auto signal = value(row, "signal");
      if (signal && std::isfinite(*signal * correction))
        row["corrected_signal"] = number(*signal * correction);
    }
  }
  add_diagnostics(row);
  return row;
}

std::vector<Row> subtract_pc(const std::vector<Row> &regions, const std::string &sample)
{
  std::map<std::tuple<std::string, std::string, int>, std::array<const Row *, 2>> pairs;
  for (const auto &row : regions)
  {
    const auto &[species, region, jet, bin] = read_key(row);
    pairs[{species, jet, bin}][region == "JC" ? 0 : 1] = &row;
  }
  Fields difference_fields = {"raw", "sumw", "signal", "background", "R_plus_Xi", "corrected_signal"};
  difference_fields.insert(difference_fields.end(), counts.begin(), counts.end());
  std::vector<Row> combined;
  for (const auto &[key, pair] : pairs)
  {
    const auto &[species, jet, bin] = key;
    const auto [jc, pc] = pair;
    Row row = identifiers({species, "JC-PC/2", jet, bin}, sample);
    row["pc_scale"] = number(pc_scale);
    copy_edges(row, jc ? *jc : *pc);
    if (!jc || !pc) row["fit_state"] = "missing_region";
    else
    {
      if (jc->count("low") && pc->count("low") &&
          (value(*jc, "low") != value(*pc, "low") || value(*jc, "high") != value(*pc, "high")))
        throw std::invalid_argument("JC and PC pT bin edges disagree for " + label({species, "JC-PC/2", jet, bin}));
      const auto &jc_state = jc->at("fit_state");
      const auto &pc_state = pc->at("fit_state");
      row["fit_state"] = jc_state == "ok" && pc_state == "ok" ? "ok" : "JC:" + jc_state + ";PC:" + pc_state;
      for (const auto &field : difference_fields)
      {
        const auto j = value(*jc, field), p = value(*pc, field);
        if (j && p) row[field] = number(*j - pc_scale * *p);
      }
    }
    // Neither the fitted yields nor the input histograms include JC/PC covariance.
    add_diagnostics(row);
    combined.push_back(std::move(row));
  }
  return combined;
}

std::vector<Row> ratio_closure(const std::vector<Row> &subtracted, const std::string &sample)
{
  std::map<std::pair<std::string, int>, std::map<std::string, const Row *>> by_bin;
  for (const auto &row : subtracted)
  {
    const auto &[species, region, jet, bin] = read_key(row);
    by_bin[{jet, bin}][species] = &row;
  }
  std::vector<Row> results;
  for (const auto &bin_group : by_bin)
  {
    const auto &[jet, bin] = bin_group.first;
    const auto &group = bin_group.second;
    auto find_value = [&](const char *species, const char *field) -> std::optional<double> {
      const auto it = group.find(species);
      return it == group.end() ? std::nullopt : value(*it->second, field);
    };
    const auto ks = group.find("Kshort");
    for (const bool sum : {true, false})
    {
      Row row = identifiers({sum ? "LambdaSum_over_2Ks" : "Lambda_over_LambdaBar", "JC-PC/2", jet, bin}, sample);
      copy_edges(row, *(ks == group.end() ? group.begin() : ks)->second);
      row["pc_scale"] = number(pc_scale);
      for (const auto &field : {"T", "corrected_signal"})
      {
        const auto l = find_value("Lambda", field);
        const auto a = find_value("LambdaBar", field);
        if (!sum) assign(row, field, divide(l, a));
        else
        {
          const auto k = find_value("Kshort", field);
          if (k && l && a) assign(row, field, divide(*l + *a, 2. * *k));
        }
      }
      add_diagnostics(row);
      row["fit_state"] = row.count("corrected_over_T") ? "ok" : "insufficient";
      results.push_back(std::move(row));
    }
  }
  return results;
}
}

void fit_mass_impl(const std::string &input, const std::string &factors_path,
                   const std::string &output, double min_neff, bool preliminary)
{
  using namespace mass_fit_detail;
  if (!std::isfinite(min_neff) || min_neff <= 0.)
    throw std::invalid_argument("Minimum effective entries must be finite and positive");
  const std::string sample = preliminary ? "preview" : "nominal";
  const auto spectra = load_spectra(input, sample);
  const auto factors = load_factors(factors_path, sample);
  if (factors.empty())
    throw std::invalid_argument("No " + sample + " train/test factors for mass closure. "
                                "Use --preliminary explicitly for combined preview tables.");

  gROOT->SetBatch(true);
  RooMsgService::instance().setGlobalKillBelow(RooFit::WARNING);
  std::set<Key> groups;
  for (const auto &[key, spectrum] : spectra) groups.insert(key);
  for (const auto &[fold_key, factor] : factors) groups.insert(fold_key.second);

  const Spectrum empty;
  std::vector<Row> regions;
  std::map<std::string, std::size_t> states;
  for (const auto &key : groups)
  {
    Row fit;
    try
    {
      const auto spectrum = spectra.find(key);
      fit = fit_spectrum(spectrum == spectra.end() ? empty : spectrum->second, models.at(std::get<0>(key)), min_neff);
    }
    catch (const std::exception &error)
    {
      std::cerr << "Fit exception in " << label(key) << ": " << error.what() << '\n';
      fit["fit_state"] = "fit_exception";
    }
    ++states[fit.at("fit_state")];
    regions.push_back(complete_region(key, std::move(fit), factors, sample));
  }
  const auto subtracted = subtract_pc(regions, sample);
  const auto ratios = ratio_closure(subtracted, sample);
  const auto region_count = regions.size();
  regions.insert(regions.end(), subtracted.begin(), subtracted.end());
  regions.insert(regions.end(), ratios.begin(), ratios.end());
  if (std::filesystem::exists(output) && !std::filesystem::is_regular_file(output))
    throw std::invalid_argument("Output is not a regular file: " + output);
  write_csv(output, output_fields, regions);
  std::cerr << "Mass fit states:";
  for (const auto &[state, count] : states) std::cerr << ' ' << state << '=' << count;
  std::cerr << "\nWrote " << region_count << " regional and " << subtracted.size() << " subtracted and "
            << ratios.size() << " ratio rows to " << output << '\n';
}
}

void fit_mass(const char *input, const char *factors, const char *output, double min_neff = 100.,
              bool preliminary = false)
{
  lfmc::fit_mass_impl(input, factors, output, min_neff, preliminary);
}
