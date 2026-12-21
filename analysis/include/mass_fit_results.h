#ifndef LAMBDA_KS_JET_MASS_FIT_RESULTS_H
#define LAMBDA_KS_JET_MASS_FIT_RESULTS_H

#include "jet_mass_spectra.h"

#include <RooAddPdf.h>
#include <RooArgList.h>
#include <RooArgSet.h>
#include <RooBernstein.h>
#include <RooConstVar.h>
#include <RooDataHist.h>
#include <RooDataSet.h>
#include <RooFitResult.h>
#include <RooGaussian.h>
#include <RooGlobalFunc.h>
#include <RooRealVar.h>

#include <TCanvas.h>
#include <TF1.h>
#include <TGraphErrors.h>
#include <TLatex.h>
#include <TLegend.h>
#include <TLine.h>
#include <TStyle.h>
#include <TParameter.h>
#include <TTree.h>

#include <algorithm>
#include <cmath>
#include <fstream>
#include <iomanip>
#include <memory>
#include <limits>
#include <string>
#include <vector>

namespace lambda_ks_jet
{
inline constexpr char mass_signal_model[] = "single Gaussian; quadratic Bernstein background";
inline constexpr char mass_fit_method[] = "RooFit extended unbinned likelihood (RooDataSet)";
inline constexpr char binned_mass_fit_method[] = "RooFit extended binned likelihood (RooDataHist; integrated PDF bins; legacy backend)";
inline constexpr char mass_signal_yield_range[] = "full_fit_range";

enum class MassFitData { Unbinned, Binned };

struct PtBinning
{
  int first = 0;
  int bins = 0;
};

inline PtBinning pt_binning(const char *caller, double min, double max, int min_entries)
{
  if (std::isfinite(min) && std::isfinite(max) && min >= 0 && max > min && min_entries >= 0)
  {
    const auto first = std::lower_bound(v0_pt_edges.begin(), v0_pt_edges.end(), min);
    const auto end = std::upper_bound(v0_pt_edges.begin(), v0_pt_edges.end(), max);
    if (end - first >= 2)
      return {static_cast<int>(first - v0_pt_edges.begin()), static_cast<int>(end - first - 1)};
  }
  Error(caller, "Choose a pT span containing at least one complete QA bin and a nonnegative minimum entry count");
  return {};
}

struct MassSpectra
{
  struct OsLs
  {
    TH1D opposite_sign, like_sign;
    std::vector<float> opposite_sign_masses;
    MassFitData mode;

    explicit OsLs(bool is_ks, MassFitData mode = MassFitData::Unbinned) : mode(mode)
    {
      configure_mass_histogram(opposite_sign, "mass_spectrum", is_ks, lambda_fit_mass_min, lambda_fit_mass_max);
      configure_mass_histogram(like_sign, "mass_spectrum_likesign", is_ks, lambda_fit_mass_min, lambda_fit_mass_max);
    }

    void fill(float mass, bool same_sign)
    {
      (same_sign ? like_sign : opposite_sign).Fill(mass);
      if (!same_sign && mode == MassFitData::Unbinned &&
          mass >= opposite_sign.GetXaxis()->GetXmin() && mass < opposite_sign.GetXaxis()->GetXmax())
        opposite_sign_masses.push_back(mass);
    }

    double entries() const
    {
      return mode == MassFitData::Binned ? opposite_sign.Integral() : opposite_sign_masses.size();
    }

    const char *method() const
    {
      return mode == MassFitData::Binned ? binned_mass_fit_method : mass_fit_method;
    }
  };

  TH1D axis;
  int first_bin;
  OsLs integrated;
  std::vector<OsLs> bins;

  MassSpectra(const PtBinning &binning, bool is_ks, MassFitData mode = MassFitData::Unbinned)
    : axis("pt_axis", ";p_{T} (GeV/c);Candidates", binning.bins, v0_pt_edges.data() + binning.first),
      first_bin(binning.first), integrated(is_ks, mode)
  {
    axis.SetDirectory(nullptr);
    bins.reserve(binning.bins);
    for (int i = 0; i < binning.bins; ++i) bins.emplace_back(is_ks, mode);
  }

  void fill(const MassCandidate &candidate, bool like_sign)
  {
    integrated.fill(candidate.mass, like_sign);
    const int bin = v0_pt_bin(candidate.pt) - first_bin;
    if (bin >= 0 && bin < axis.GetNbinsX()) bins[bin].fill(candidate.mass, like_sign);
  }

  void fill(const MassPair &pair) { fill(pair.candidate, pair.like_sign); }
};

struct FitRow
{
  double pt_low = NAN, pt_high = NAN, entries = 0, likesign_entries = 0, signal = NAN, signal_error = NAN;
  bool fit_ok = false;
  std::string state;
};

struct MassFitConfig
{
  const char *particle;
  const char *file_stem;
  double seed_min, seed_max, nominal_mass, initial_sigma;
  double pdg_mass_mev = 0;
};

// PDG 2026 reference masses in MeV/c^2.
inline constexpr MassFitConfig ks_mass_fit{"Kshort", "ks", 0.470, 0.510, 0.4976, 0.005, 497.611};
inline constexpr MassFitConfig lambda_mass_fit{"Lambda", "lambda", 1.108, 1.120, 1.1157, 0.002, 1115.683};

inline void draw_failed_mass_fit(const TH1D &data, const MassFitConfig &config, const TString &folder,
                                 const char *bin_tag, const char *label, const TString &reason)
{
  gStyle->SetOptTitle(0);
  gStyle->SetOptStat(0);
  TCanvas canvas("c_mass_fit_diagnostic", config.particle, 1000, 750);
  canvas.SetLeftMargin(0.13);
  canvas.SetBottomMargin(0.15);
  data.DrawCopy("E");
  TLatex text;
  text.SetNDC();
  text.SetTextSize(0.032);
  text.DrawLatex(0.17, 0.85, label);
  text.SetTextColor(kRed + 1);
  text.DrawLatex(0.17, 0.78, reason);
  canvas.SaveAs(folder + "/" + config.file_stem + "_mass_fit_ptbin_" + bin_tag + ".png");
}

inline void fit_opposite_sign(const MassSpectra::OsLs &spectra, const MassFitConfig &config,
                              const char *input, const TString &folder, const char *bin_tag,
                              const char *label, FitRow &row)
{
  const auto &spectrum = spectra.opposite_sign;
  const double fit_min = spectrum.GetXaxis()->GetXmin(), fit_max = spectrum.GetXaxis()->GetXmax();
  const double bin_width = spectrum.GetBinWidth(1), fit_width = fit_max - fit_min;
  RooRealVar mass("mass", "V0 invariant mass", fit_min, fit_max, "GeV");
  RooArgSet observable(mass);
  const bool binned = spectra.mode == MassFitData::Binned;
  std::unique_ptr<RooAbsData> data;
  if (binned)
  {
    mass.setBins(spectrum.GetNbinsX());
    data = std::make_unique<RooDataHist>("opposite_sign", "Binned opposite-sign masses", RooArgList(mass), &spectrum);
  }
  else
  {
    auto unbinned = std::make_unique<RooDataSet>("opposite_sign", "Unbinned opposite-sign masses", observable);
    for (float value : spectra.opposite_sign_masses)
    {
      mass.setVal(value);
      unbinned->add(observable);
    }
    data = std::move(unbinned);
  }

  RooRealVar mean("mean", "Gaussian mean", config.nominal_mass, fit_min, fit_max);
  RooRealVar sigma("sigma", "Gaussian width", config.initial_sigma, bin_width / 5, fit_width / 4);
  RooGaussian signal_pdf("signal_pdf", "Gaussian signal", mass, mean, sigma);
  RooConstVar b0("b0", "First Bernstein coefficient", 1.0);
  RooRealVar b1("b1", "Second Bernstein coefficient", 1.0, 0.0, 100.0);
  RooRealVar b2("b2", "Third Bernstein coefficient", 1.0, 0.0, 100.0);
  RooBernstein background_pdf("background_pdf", "Quadratic background", mass, RooArgList(b0, b1, b2));

  const double seed_entries = spectrum.Integral(spectrum.FindFixBin(config.seed_min + 1e-9),
                                                spectrum.FindFixBin(config.seed_max - 1e-9));
  const double seed_fraction = (config.seed_max - config.seed_min) / fit_width;
  const double background_seed = (row.entries - seed_entries) * seed_fraction / (1.0 - seed_fraction);
  const double signal_seed = std::clamp(seed_entries - background_seed, 0.05 * row.entries, 0.9 * row.entries);
  RooRealVar signal_count("N_signal_fit_range", "Signal yield over the fit range",
                          signal_seed, 0.0, 2.0 * row.entries);
  RooRealVar background_count("N_background_fit_range", "Background yield over the fit range",
                              row.entries - signal_seed, 0.0, 2.0 * row.entries);
  RooAddPdf model("model", "Gaussian plus quadratic background",
                  RooArgList(signal_pdf, background_pdf), RooArgList(signal_count, background_count));

  const auto integrate_bins = binned ? RooFit::IntegrateBins(1.e-4) : RooCmdArg::none();
  // RooBinSamplingPdf in ROOT 6.32 needs the legacy evaluation backend for extended normalization.
  const RooCmdArg backend = binned ? RooFit::EvalBackend("legacy") : RooCmdArg::none();
  const auto offset = binned ? RooFit::Offset("bin") : RooFit::Offset(true);
  const auto normalized = [&]()
  {
    return !binned || std::abs(signal_count.getVal() + background_count.getVal() - row.entries) <=
                          std::max(1.0, 1.e-3 * row.entries);
  };
  std::unique_ptr<RooFitResult> result(model.fitTo(*data, RooFit::Extended(true), RooFit::Save(true),
                                                   RooFit::PrintLevel(-1), offset, integrate_bins, backend));
  if (binned && (!result || result->status() != 0 || result->covQual() != 3 || !normalized()))
  {
    std::unique_ptr<RooFitResult> retry(model.fitTo(*data, RooFit::Extended(true), RooFit::Save(true),
        RooFit::PrintLevel(-1), offset, RooFit::Strategy(2), integrate_bins, backend));
    result = std::move(retry);
  }
  if (result) result->Write("fit_result");
  const TString log_folder = folder + "/fit_result_log";
  gSystem->mkdir(log_folder, true);
  if (!result || result->status() != 0 || result->covQual() != 3 || !normalized())
  {
    const int status = result ? result->status() : -1;
    const int covariance = result ? result->covQual() : -1;
    const bool bad_normalization = result && status == 0 && covariance == 3 && !normalized();
    row.state = bad_normalization ? "normalization_failed" : "fit_failed";
    const TString reason = bad_normalization ? TString("Fit rejected: yield normalization") :
        TString::Format("Fit rejected: status %d, covariance quality %d", status, covariance);
    Warning("fit_opposite_sign", "%s: %s fit status=%d, covariance quality=%d",
            config.particle, folder.Data(), status, covariance);
    std::ofstream report((log_folder + "/fit_result_ptbin_" + bin_tag + ".txt").Data());
    report << std::setprecision(10) << "Input: " << input << "\nMethod: " << spectra.method()
           << '\n' << label << "\nFit range: [" << fit_min << ", " << fit_max << "] GeV"
           << "\nEvents fitted: " << row.entries << '\n' << reason
           << "\nModel total: " << signal_count.getVal() + background_count.getVal() << '\n';
    const TString diagnostic = bad_normalization ? TString("Yield normalization mismatch") :
        TString::Format("Fit status %d, covariance quality %d", status, covariance);
    draw_failed_mass_fit(spectrum, config, folder, bin_tag, label, diagnostic);
    return;
  }

  const double yield = signal_count.getVal();
  const double yield_error = signal_count.getError();
  if (!std::isfinite(yield) || yield < 0 || !std::isfinite(yield_error) || yield_error < 0) return;
  const double background_yield = background_count.getVal();

  // Export the fitted PDFs in counts per histogram bin for plots and existing ROOT readers.
  mass.setVal(mean.getVal());
  const double amplitude = signal_count.getVal() * bin_width * signal_pdf.getVal(&observable);
  const double scale = 3 * background_count.getVal() * bin_width / (fit_width * (1 + b1.getVal() + b2.getVal()));
  const double slope = 2 * scale * (b1.getVal() - 1) / fit_width;
  const double curvature = scale * (1 - 2 * b1.getVal() + b2.getVal()) / (fit_width * fit_width);
  TF1 total("total", "gaus(0)+[3]+[4]*(x-[6])+[5]*(x-[6])*(x-[6])", fit_min, fit_max);
  total.SetParameters(amplitude, mean.getVal(), sigma.getVal(), scale, slope, curvature, fit_min);
  total.FixParameter(6, fit_min);
  TF1 signal("signal", "gaus", fit_min, fit_max);
  signal.SetParameters(amplitude, mean.getVal(), sigma.getVal());
  TF1 background("background", "[0]+[1]*(x-[3])+[2]*(x-[3])*(x-[3])", fit_min, fit_max);
  background.SetParameters(scale, slope, curvature, fit_min);
  background.FixParameter(3, fit_min);

  std::unique_ptr<TH1D> hist(static_cast<TH1D *>(spectrum.Clone(Form("%s_mass_data", config.file_stem))));
  hist->SetDirectory(nullptr);
  std::unique_ptr<TH1D> residual(static_cast<TH1D *>(spectrum.Clone("residual")));
  residual->SetDirectory(nullptr);
  residual->Reset();
  residual->GetYaxis()->SetTitle("Data - fit");
  double chi2 = 0;
  int fitted_bins = 0;
  for (int bin = 1; bin <= hist->GetNbinsX(); ++bin)
  {
    const double low = hist->GetBinLowEdge(bin);
    const double expected = total.Integral(low, low + bin_width) / bin_width;
    const double difference = hist->GetBinContent(bin) - expected;
    residual->SetBinContent(bin, difference);
    residual->SetBinError(bin, hist->GetBinError(bin));
    if (expected > 0)
    {
      chi2 += difference * difference / expected;
      ++fitted_bins;
    }
  }
  const int ndf = fitted_bins - result->floatParsFinal().getSize();
  row.signal = yield;
  row.signal_error = yield_error;
  row.state = ndf > 0 && chi2 / ndf > 3 ? "poor_fit" : "ok";
  row.fit_ok = row.state == "ok";

  std::ofstream report((log_folder + "/fit_result_ptbin_" + bin_tag + ".txt").Data());
  report << std::setprecision(10) << "Input: " << input << "\nModel: " << mass_signal_model
         << "\nMethod: " << spectra.method() << "\n" << label
         << "\nFit range: [" << fit_min << ", " << fit_max << "] GeV"
         << "\nEvents fitted: " << data->sumEntries()
         << "\nFit status: " << result->status() << "\nCovariance quality: " << result->covQual()
         << "\nMean = " << mean.getVal() << " +/- " << mean.getError()
         << "\nSigma = " << sigma.getVal() << " +/- " << sigma.getError()
         << "\nN_signal = " << yield << " +/- " << yield_error << " (full fit range)"
         << "\nN_background (full fit range) = " << background_yield
         << "\nModel total: " << yield + background_yield
         << "\nPearson chi2 / ndf = " << chi2 << " / " << ndf << "\nFit state: " << row.state << '\n';

  gStyle->SetOptTitle(0);
  gStyle->SetOptStat(0);
  gStyle->SetOptFit(0);
  TCanvas canvas("c_mass_fit", config.particle, 1000, 750);
  canvas.SetLeftMargin(0.13);
  canvas.SetBottomMargin(0.15);
  hist->GetYaxis()->SetTitle(Form("Candidates / (%.2f MeV)", 1000 * bin_width));
  hist->SetMarkerStyle(20);
  hist->SetMarkerSize(0.6);
  hist->SetMinimum(0);
  hist->SetMaximum(1.3 * std::max(hist->GetMaximum(), total.GetMaximum()));
  hist->Draw("E");
  total.SetNpx(1000);
  total.SetLineColor(kRed + 1);
  total.Draw("same");
  signal.SetNpx(1000);
  signal.SetLineColor(kBlue + 1);
  signal.SetLineStyle(2);
  signal.Draw("same");
  background.SetLineColor(kGreen + 2);
  background.SetLineStyle(3);
  background.Draw("same");
  TLegend legend(0.60, 0.62, 0.90, 0.88);
  legend.SetBorderSize(0);
  legend.SetFillStyle(0);
  legend.SetTextSize(0.030);
  legend.SetHeader("#bf{#it{sPHENIX}} Internal");
  legend.AddEntry(hist.get(), "Opposite-sign data", "lep");
  legend.AddEntry(&total, "Total fit", "l");
  legend.AddEntry(&signal, "Gaussian signal", "l");
  legend.AddEntry(&background, "Polynomial background", "l");
  legend.Draw();
  TLatex text;
  text.SetNDC();
  text.SetTextSize(0.032);
  text.DrawLatex(0.17, 0.85, label);
  text.DrawLatex(0.62, 0.55, Form("N_{sig} (fit range) = %.0f #pm %.0f", yield, yield_error));
  text.DrawLatex(0.62, 0.50, Form("#mu = %.1f MeV, #sigma = %.1f MeV", 1000 * mean.getVal(), 1000 * sigma.getVal()));
  text.DrawLatex(0.62, 0.45, Form("#chi^{2}/ndf = %.1f/%d", chi2, ndf));
  canvas.SaveAs(folder + "/" + config.file_stem + "_mass_fit_ptbin_" + bin_tag + ".png");

  hist->Write();
  residual->Write();
  total.Write();
  signal.Write();
  background.Write();
  TParameter<double>("N_signal", yield).Write();
  TParameter<double>("N_signal_error", yield_error).Write();
  TNamed("regions", Form("fit=[%.6f,%.6f]; signal=[%.6f,%.6f]",
                         fit_min, fit_max, fit_min, fit_max)).Write();
  TNamed("jet_region", label).Write();
  TNamed("signal_model", mass_signal_model).Write();
  TNamed("fit_method", spectra.method()).Write();
}

inline bool fit_mass_bin(TDirectory &group, const TString &directory, const char *bin_tag, const char *label,
                         const MassSpectra::OsLs &hist, const char *input, int min_entries,
                         const MassFitConfig &config, FitRow &row)
{
  const TString name = TString(bin_tag) == "all" ? TString("all_v0_pt") : TString::Format("pt_%s", bin_tag);
  auto *destination = group.mkdir(name);
  if (!destination) return false;
  TDirectory::TContext context(destination);
  hist.opposite_sign.Write();
  hist.like_sign.Write();
  row.entries = hist.entries();
  row.likesign_entries = hist.like_sign.Integral();
  row.fit_ok = false;
  row.signal = row.signal_error = NAN;
  if (row.entries <= 0) row.state = "empty";
  else if (row.entries < min_entries) row.state = "low_statistics";
  else
  {
    row.state = "fit_failed";
    fit_opposite_sign(hist, config, input, directory, bin_tag, label, row);
  }
  TNamed("fit_state", row.state.c_str()).Write();
  return true;
}

inline bool write_peak_parameter_plots(TDirectory &group, const TString &directory,
                                      const MassFitConfig &config)
{
  auto *summary = group.Get<TTree>("fit_summary");
  if (!summary || !summary->GetEntries())
  {
    Error("write_peak_parameter_plots", "Missing pT-bin summary in %s", group.GetPath());
    return false;
  }

  TTreeReader reader(summary);
  TTreeReaderValue<double> low(reader, "pt_low"), high(reader, "pt_high");
  TTreeReaderValue<Bool_t> valid(reader, "fit_ok");
  TGraphErrors mean, sigma;
  double xmin = std::numeric_limits<double>::infinity();
  double xmax = -xmin;
  int index = 0;
  while (reader.Next())
  {
    const int bin = index++;
    if (!std::isfinite(*low) || !std::isfinite(*high) || *high <= *low)
    {
      Error("write_peak_parameter_plots", "Invalid pT bin in %s", group.GetPath());
      return false;
    }
    xmin = std::min(xmin, *low);
    xmax = std::max(xmax, *high);
    if (!*valid) continue;
    const auto *result = group.Get<RooFitResult>(Form("pt_%03d/fit_result", bin));
    const auto *mu = result ? dynamic_cast<const RooRealVar *>(result->floatParsFinal().find("mean")) : nullptr;
    const auto *width = result ? dynamic_cast<const RooRealVar *>(result->floatParsFinal().find("sigma")) : nullptr;
    if (!mu || !width || !std::isfinite(mu->getVal()) || !std::isfinite(width->getVal()) ||
        !std::isfinite(mu->getError()) || !std::isfinite(width->getError()) || width->getVal() <= 0 ||
        mu->getError() < 0 || width->getError() < 0)
    {
      Error("write_peak_parameter_plots", "Missing or invalid peak parameters in %s/pt_%03d", group.GetPath(), bin);
      return false;
    }
    const double x = (*low + *high) / 2;
    const double ex = (*high - *low) / 2;
    const int point = mean.GetN();
    mean.SetPoint(point, x, 1000 * mu->getVal());
    mean.SetPointError(point, ex, 1000 * mu->getError());
    sigma.SetPoint(point, x, 1000 * width->getVal());
    sigma.SetPointError(point, ex, 1000 * width->getError());
  }
  if (index != summary->GetEntries()) return false;

  const TString output = directory + "/peak_parameters";
  gSystem->mkdir(output, true);
  const auto draw = [&](TGraphErrors &graph, const char *name, const char *axis_title,
                        double default_min, double default_max, double reference_mass = 0)
  {
    const bool has_reference = reference_mass > 0;
    double ymin = default_min, ymax = default_max;
    if (graph.GetN())
    {
      ymin = std::numeric_limits<double>::infinity();
      ymax = -ymin;
      for (int i = 0; i < graph.GetN(); ++i)
      {
        ymin = std::min(ymin, graph.GetPointY(i) - graph.GetErrorY(i));
        ymax = std::max(ymax, graph.GetPointY(i) + graph.GetErrorY(i));
      }
      if (has_reference)
      {
        ymin = std::min(ymin, reference_mass);
        ymax = std::max(ymax, reference_mass);
      }
      const double pad = std::max(0.10, 0.16 * (ymax - ymin));
      ymin -= pad;
      ymax += pad;
    }
    TCanvas canvas(name, axis_title, 900, 700);
    canvas.SetLeftMargin(0.16);
    canvas.SetBottomMargin(0.13);
    auto *frame = canvas.DrawFrame(xmin, ymin, xmax, ymax);
    frame->SetStats(false);
    frame->SetTitle(Form(";V^{0} p_{T} (GeV/c);%s", axis_title));
    TLine pdg_line(xmin, reference_mass, xmax, reference_mass);
    if (has_reference)
    {
      pdg_line.SetLineColor(kBlack);
      pdg_line.SetLineStyle(kDashed);
      pdg_line.SetLineWidth(2);
      pdg_line.Draw("same");
    }
    graph.SetLineColor(kBlue + 1);
    graph.SetMarkerColor(kBlue + 1);
    graph.SetMarkerStyle(20);
    graph.SetLineWidth(2);
    graph.Draw("P same");
    if (!graph.GetN())
    {
      TLatex label;
      label.SetNDC();
      label.SetTextAlign(22);
      label.DrawLatex(0.52, has_reference ? 0.61 : 0.53, "No valid fit bins");
    }
    canvas.SaveAs(output + "/" + name + ".png");
  };
  draw(mean, "mu_vs_pt", "Fitted peak #mu (MeV/c^{2})", 1000 * config.nominal_mass - 5,
       1000 * config.nominal_mass + 5, config.pdg_mass_mev);
  draw(sigma, "sigma_vs_pt", "Fitted width #sigma (MeV/c^{2})", 0, 12);
  return true;
}

inline bool write_mass_fits(TDirectory &group, MassSpectra &spectra, const char *input,
                     const TString &directory, int min_entries, const MassFitConfig &config)
{
  TDirectory::TContext context(&group);
  FitRow row;
  if (!fit_mass_bin(group, directory, "all", "All V^{0} p_{T}", spectra.integrated,
                    input, min_entries, config, row)) return false;

  TTree summary("fit_summary", "Signal yields by V0 pT bin");
  summary.SetDirectory(nullptr);
  summary.Branch("pt_low", &row.pt_low);
  summary.Branch("pt_high", &row.pt_high);
  summary.Branch("entries", &row.entries);
  summary.Branch("likesign_entries", &row.likesign_entries);
  summary.Branch("fit_ok", &row.fit_ok);
  summary.Branch("state", &row.state);
  summary.Branch("N_signal", &row.signal);
  summary.Branch("N_signal_error", &row.signal_error);
  for (int i = 0; i < spectra.axis.GetNbinsX(); ++i)
  {
    row.pt_low = spectra.axis.GetXaxis()->GetBinLowEdge(i + 1);
    row.pt_high = spectra.axis.GetXaxis()->GetBinUpEdge(i + 1);
    const TString tag = TString::Format("%03d", i);
    const TString label = TString::Format("%.1f < V^{0} p_{T} < %.1f GeV/c", row.pt_low, row.pt_high);
    if (!fit_mass_bin(group, directory, tag, label, spectra.bins[i], input, min_entries, config, row))
      return false;
    summary.Fill();
  }
  summary.Write();
  return write_peak_parameter_plots(group, directory, config);
}

inline void fit_matched_regions(const char *caller, const char *input, const char *matching_dir, const char *output_dir,
                         double radius, bool is_ks, PtBinning binning, int min_entries, double cone_max,
                         bool split_jet_pt, const char *run_list)
{
  const int radius_code = jet_radius_code(caller, radius);
  if (!radius_code || !binning.bins || !valid_cone_max(caller, cone_max)) return;
  const TString dataset = input_directory(input);
  const auto requested = read_run_list(caller, run_list, dataset);
  if (requested.empty()) return;
  const TString pattern = matched_file_pattern(dataset, matching_dir);
  const auto runs = available_runs(caller, {pattern}, requested);
  if (runs.empty()) return;

  // The inclusive jet pT group is always the first group.
  const char *jet_groups[] = {"pt5_inf", "pt5_10", "pt10_inf"};
  const int n_groups = split_jet_pt ? 3 : 1;
  std::vector<MassSpectra> spectra[jet_region_names.size()][silicon_categories.size()][3];
  for (auto &region : spectra)
    for (auto &category : region)
      for (int j = 0; j < n_groups; ++j)
      {
        auto &group = category[j];
        group.reserve(is_ks ? 1 : 3);
        group.emplace_back(binning, is_ks);
        if (!is_ks)
        {
          group.emplace_back(binning, false);
          group.emplace_back(binning, false);
        }
      }

  if (!visit_matched_candidates(caller, pattern, runs, is_ks, radius_code, cone_max,
      [&](const MassPair &pair)
      {
        const auto fill_group = [&](std::vector<MassSpectra> &group)
        {
          group[Combined].fill(pair);
          if (!is_ks && pair.candidate.species != Combined) group[pair.candidate.species].fill(pair);
        };
        for (auto category : {SiliconCategory::Inclusive, pair.candidate.silicon})
        {
          auto &groups = spectra[static_cast<int>(pair.region)][silicon_index(category)];
          fill_group(groups[0]);
          if (split_jet_pt) fill_group(groups[1 + jet_pt_bin(pair.jet_pt)]);
        }
      })) return;

  TString folder = output_dir ? TString(output_dir) :
      analysis_directory(dataset, "fit") + TString::Format("/R%02d", radius_code);
  if (!output_dir && cone_max != 0.4) folder += TString::Format("/cone_%.6g", cone_max);
  gSystem->mkdir(folder.Data(), true);
  const TString path = folder + (is_ks ? "/ks_fits.root" : "/lambda_fits.root");
  TFile output(path, "RECREATE");
  if (output.IsZombie()) return;
  write_jet_mass_metadata(pattern, runs, radius_code, cone_max);
  const auto &config = is_ks ? ks_mass_fit : lambda_mass_fit;
  TNamed("signal_model", mass_signal_model).Write();
  TNamed("fit_method", mass_fit_method).Write();
  TNamed("signal_yield_range", mass_signal_yield_range).Write();

  const char *species[] = {"Combined", "Lambda", "LambdaBar"};
  for (std::size_t r = 0; r < jet_region_names.size(); ++r)
  {
    auto *region = output.mkdir(jet_region_names[r]);
    if (!region) return;
    for (auto silicon : silicon_categories)
    {
      auto *category = region->mkdir(silicon_name(silicon));
      if (!category) return;
      for (int j = 0; j < n_groups; ++j)
      {
        auto *group = j == 0 ? category : category->mkdir(jet_groups[j]);
        if (!group) return;
        const TString group_dir = folder + (is_ks ? "/ks/" : "/lambda/") +
                                  jet_region_names[r] + "/" + silicon_name(silicon) + "/" + jet_groups[j];
        auto &samples = spectra[r][silicon_index(silicon)][j];
        for (std::size_t k = 0; k < samples.size(); ++k)
        {
          auto *destination = is_ks ? group : group->mkdir(species[k]);
          const TString fit_dir = is_ks ? group_dir : group_dir + "/" + species[k];
          if (!destination || !write_mass_fits(*destination, samples[k], pattern.Data(),
              fit_dir, min_entries, config)) return;
        }
      }
    }
  }
  output.Close();
  std::cout << "Saved integrated and pT-binned fits in " << path << std::endl;
}
}

#endif
