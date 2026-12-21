#include "../include/jet_event_matching.h"
#include "../include/v0_candidate_categories.h"

#include <TCanvas.h>
#include <TChain.h>
#include <TColor.h>
#include <TError.h>
#include <TFile.h>
#include <TH1D.h>
#include <TH2D.h>
#include <TLatex.h>
#include <TLegend.h>
#include <TMath.h>
#include <TNamed.h>
#include <TPad.h>
#include <TStopwatch.h>
#include <TString.h>
#include <TStyle.h>
#include <TSystem.h>
#include <TTree.h>
#include <TTreeReader.h>
#include <TTreeReaderArray.h>
#include <TTreeReaderValue.h>

#include <algorithm>
#include <array>
#include <cmath>
#include <fstream>
#include <iostream>
#include <memory>
#include <string>
#include <vector>

namespace
{
constexpr const char *matching_jet_pt_titles[] = {
    "5 < p_{T}^{calib} #leq 10 GeV/c", "p_{T}^{calib} > 10 GeV/c", "p_{T}^{calib} > 5 GeV/c"};
constexpr const char *matching_pair_modes[] = {"all_pairs", "nearest"};
constexpr const char *matching_jet_pt_groups[] = {"pt5_10", "pt10_inf", "pt5_inf"};

void draw_matching_overview_pad(TCanvas &overview, int pad, TH1 &histogram,
                                const TString &radius_text, const char *pt_range)
{
  const bool is_map = histogram.GetDimension() == 2;
  overview.cd(pad);
  gPad->SetLeftMargin(0.14);
  gPad->SetBottomMargin(0.14);
  gPad->SetRightMargin(is_map ? 0.17 : 0.06);
  gPad->SetLogz(is_map && histogram.GetMaximum() > 0);
  histogram.Draw(is_map ? "COLZ" : "hist");

  TLatex radius;
  radius.SetNDC();
  radius.SetTextSize(0.04);
  radius.DrawLatex(0.16, 0.94, radius_text.Data());

  TLatex jet_pt;
  jet_pt.SetNDC();
  jet_pt.SetTextFont(42);
  jet_pt.SetTextSize(0.04);
  jet_pt.SetTextAlign(31);
  jet_pt.DrawLatex(1.0 - gPad->GetRightMargin(), 0.94, pt_range);
}

double radial_disk_area(double radius)
{
  const double pi = TMath::Pi();
  if (radius <= pi) return pi * radius * radius;
  // The wrapped difference only covers |delta phi| <= pi.
  return 2 * (pi * std::sqrt((radius - pi) * (radius + pi)) + radius * radius * std::asin(pi / radius));
}

std::unique_ptr<TH1D> radial_density(const TH1D &counts)
{
  const TString name = TString(counts.GetName()) + "_density";
  auto density = std::unique_ptr<TH1D>(static_cast<TH1D *>(counts.Clone(name)));
  density->SetDirectory(nullptr);
  density->GetYaxis()->SetTitle("Pairs per unit angular area");
  density->SetMinimum(0);
  const auto &axis = *counts.GetXaxis();
  for (int i = 1; i <= axis.GetNbins(); ++i)
  {
    const double area = radial_disk_area(axis.GetBinUpEdge(i)) - radial_disk_area(axis.GetBinLowEdge(i));
    density->SetBinContent(i, counts.GetBinContent(i) / area);
    density->SetBinError(i, counts.GetBinError(i) / area);
  }
  // Underflow and overflow have no finite annulus boundaries.
  for (int i : {0, axis.GetNbins() + 1})
  {
    density->SetBinContent(i, 0);
    density->SetBinError(i, 0);
  }
  density->SetEntries(counts.GetEntries());
  return density;
}

void draw_radial_density(TCanvas &canvas, const TH1D &counts, const TString &folder,
                         const TString &radius_text, const char *pt_range, TDirectory *output = nullptr)
{
  const auto density = radial_density(counts);
  draw_matching_overview_pad(canvas, 0, *density, radius_text, pt_range);
  canvas.SaveAs(folder + "/" + density->GetName() + ".png");
  if (output) output->WriteObject(density.get(), density->GetName());
}

bool draw_radius_comparison(const TString &source_base, const TString &output_base,
                            const char *source_species, const char *output_species, bool bc_zero_only)
{
  using namespace lambda_ks_jet;
  std::array<std::unique_ptr<TFile>, jet_radii.size()> files;
  TString reference_runs, reference_selection;
  for (std::size_t index = 0; index < jet_radii.size(); ++index)
  {
    TString folder = source_base + TString::Format("/R%02d", jet_radii[index]);
    if (!bc_zero_only) folder += "/allBC";
    const TString path = folder + "/" + source_species + "/matching.root";
    files[index].reset(TFile::Open(path, "READ"));
    if (!files[index] || files[index]->IsZombie())
    {
      Error("plot_v0_jet_radius_comparison", "Cannot read %s", path.Data());
      return false;
    }
    const auto *runs = files[index]->Get<TNamed>("input_runs");
    const auto *selection = files[index]->Get<TNamed>("selection");
    if (!runs || !selection)
    {
      Error("plot_v0_jet_radius_comparison", "Missing selection metadata in %s", path.Data());
      return false;
    }
    if (index == 0)
    {
      reference_runs = runs->GetTitle();
      reference_selection = selection->GetTitle();
    }
    else if (reference_runs != runs->GetTitle() || reference_selection != selection->GetTitle())
    {
      Error("plot_v0_jet_radius_comparison", "Input runs or selections differ across radii in %s", path.Data());
      return false;
    }
  }

  const int colors[] = {TColor::GetColor("#0072B2"), TColor::GetColor("#D55E00"),
                        TColor::GetColor("#009E73"), TColor::GetColor("#CC79A7"),
                        TColor::GetColor("#805800"), TColor::GetColor("#56B4E9"), kBlack};
  TString root = output_base + "/radius_comparison";
  if (!bc_zero_only) root += "/allBC";
  for (const auto category : silicon_categories)
  {
    const char *category_name = silicon_name(category);
    const TString folder = root + "/" + output_species + "/" + category_name;
    gSystem->mkdir(folder, true);
    for (const char *mode : {"nearest", "all_pairs"})
    {
      const TString name = TString::Format("delta_R_%s_pt5_inf", mode);
      const TString key = TString(category_name) + "/" + name;
      std::array<TH1D *,jet_radii.size()> histograms{};
      double largest = 0.0;
      for (std::size_t index = 0; index < histograms.size(); ++index)
      {
        auto *histogram = files[index]->Get<TH1D>(key);
        if (!histogram)
        {
          Error("plot_v0_jet_radius_comparison", "Missing %s in %s", key.Data(), files[index]->GetName());
          return false;
        }
        histograms[index] = histogram;
        histogram->SetStats(false);
        histogram->SetLineColor(colors[index]);
        histogram->SetLineWidth(2);
        largest = std::max(largest, histogram->GetMaximum());
      }

      TCanvas canvas("c_jet_radius_comparison", "V0–jet radius comparison", 1000, 750);
      canvas.cd();
      gPad->SetLeftMargin(0.14);
      gPad->SetBottomMargin(0.14);
      gPad->SetTopMargin(0.12);
      auto *axis = histograms.front();
      axis->SetMinimum(0);
      axis->SetMaximum(largest > 0 ? 1.20 * largest : 1.0);
      axis->Draw("hist");
      TLegend legend(0.71, 0.56, 0.90, 0.86);
      legend.SetBorderSize(0);
      legend.SetFillStyle(0);
      legend.SetTextSize(0.034);
      for (std::size_t index = 0; index < histograms.size(); ++index)
      {
        if (index > 0) histograms[index]->Draw("hist same");
        legend.AddEntry(histograms[index], Form("R = %.1f", jet_radii[index] / 10.0), "l");
      }
      legend.Draw();

      TLatex label;
      label.SetNDC();
      label.SetTextSize(0.036);
      const char *particle = TString(output_species) == "Kshort" ? "K_{S}^{0}" : "#Lambda + #bar{#Lambda}";
      const char *pair_type = TString(mode) == "nearest" ? "Nearest jet" : "All pairs";
      label.DrawLatex(0.14, 0.92, Form("%s, %s, %s", particle, category_name, pair_type));
      label.SetTextAlign(31);
      label.DrawLatex(1 - gPad->GetRightMargin(), 0.92, matching_jet_pt_titles[2]);
      canvas.SaveAs(folder + "/" + name + ".png");
    }
  }
  return true;
}

// Independent histograms, counters and output files for each species.
bool plot_v0_jet_channel(const std::vector<int> &runs, const char *input_file, const char *particle,
                         const char *output_dir, const char *tree_name, bool bc_zero_only, int radius_code)
{
  using lambda_ks_jet::match_branch;
  TStopwatch timer;
  timer.Start();
  TChain tree(tree_name);
  tree.SetCacheSize(8 * 1024 * 1024);
  if (!lambda_ks_jet::add_matched_runs(tree, "plot_v0_jet", input_file, runs)) return false;
  TTreeReader reader(&tree);
  TTreeReaderValue<float> pvz(reader, "primary_vertex_z");
  // Raw matched trees contain all finite jet axes. Recompute the nearest
  // axis after the fiducial cut, including when the cached nearest lies outside.
  TTreeReaderArray<int> all_index(reader, match_branch("all_pairs_jet_index", radius_code).Data());
  TTreeReaderArray<float> jet_eta(reader, Form("jet_unsubjet%02d_eta", radius_code));
  TTreeReaderArray<float> all_pt(reader, match_branch("all_pairs_jet_pt", radius_code).Data());
  TTreeReaderArray<double> all_deta(reader, match_branch("all_pairs_delta_eta", radius_code).Data());
  TTreeReaderArray<double> all_dphi(reader, match_branch("all_pairs_delta_phi", radius_code).Data());
  TTreeReaderArray<double> all_dr(reader, match_branch("all_pairs_delta_r", radius_code).Data());
  const double jet_radius = radius_code / 10.0;
  TTreeReaderValue<int> bc1(reader, "track_1_bunch_crossing");
  TTreeReaderValue<int> bc2(reader, "track_2_bunch_crossing");
  TTreeReaderValue<float> eta(reader, Form("%s_pseudorapidity", particle));
  TTreeReaderValue<float> phi(reader, Form("%s_phi", particle));
  TTreeReaderValue<float> mass(reader, Form("%s_mass", particle));
  TTreeReaderValue<unsigned int> nmvtx1(reader, "track_1_MVTX_nHits");
  TTreeReaderValue<unsigned int> nmvtx2(reader, "track_2_MVTX_nHits");
  TTreeReaderValue<unsigned int> nintt1(reader, "track_1_INTT_nHits");
  TTreeReaderValue<unsigned int> nintt2(reader, "track_2_INTT_nHits");
  const bool is_ks = std::string(particle) == "K_S0";
  const double mass_min = is_ks ? 0.475 : 1.110;
  const double mass_max = is_ks ? 0.512 : 1.122;

  const auto &mode = matching_pair_modes;
  const auto &group = matching_jet_pt_groups;
  const char *label = is_ks ? "K_{S}^{0}" : "#Lambda^{0} + c.c.";
  const int color[] = {kBlue + 1, kRed + 1, kBlack};
  using lambda_ks_jet::SiliconCategory;
  using lambda_ks_jet::silicon_categories;
  using lambda_ks_jet::silicon_index;
  using lambda_ks_jet::silicon_name;

  struct Geometry
  {
    TH1D h_eta[2][3], h_phi[2][3], h_dr[2][3], cutflow;
    TH2D h_map[2][3];
    Long64_t nearest_0p4 = 0, nearest_1p0 = 0;
  };
  Geometry histograms[4];
  const char *cuts[] = {"Joined & triggered input", "PV z and crossing selection", "Mass window", "Silicon category",
                        "Finite V0 angles", "Eligible jet of this radius", "Nearest dR<0.4"};
  constexpr int n_cuts = 7;
  for (auto &sample : histograms)
  {
    auto &h_eta = sample.h_eta;
    auto &h_phi = sample.h_phi;
    auto &h_dr = sample.h_dr;
    auto &h_map = sample.h_map;
    for (int m = 0; m < 2; ++m)
    {
      for (int b = 0; b < 3; ++b)
      {
        const TString suffix = Form("%s_%s", mode[m], group[b]);
        const TString title = Form("%s-jet, %s: %s", label, mode[m], matching_jet_pt_titles[b]);
        h_eta[m][b].SetName("delta_eta_" + suffix);
        h_eta[m][b].SetTitle(title + ";#Delta#eta = #eta_{V^{0}} - #eta_{jet};Pairs");
        h_eta[m][b].SetBins(50, -3, 3);
        h_phi[m][b].SetName("delta_phi_" + suffix);
        h_phi[m][b].SetTitle(title + ";#Delta#phi = #phi_{V^{0}} - #phi_{jet} (rad);Pairs");
        h_phi[m][b].SetBins(50, -TMath::Pi(), TMath::Pi());
        h_dr[m][b].SetName("delta_R_" + suffix);
        h_dr[m][b].SetTitle(title + ";#Delta R;Pairs");
        h_dr[m][b].SetBins(120, 0, 6);
        h_map[m][b].SetName("delta_eta_phi_" + suffix);
        h_map[m][b].SetTitle(title + ";#Delta#eta;#Delta#phi (rad);Pairs");
        h_map[m][b].SetBins(50, -3, 3, 50, -TMath::Pi(), TMath::Pi());
        TH1 *histograms[] = {&h_eta[m][b], &h_phi[m][b], &h_dr[m][b], &h_map[m][b]};
        for (TH1 *h : histograms)
        {
          h->SetDirectory(nullptr);
          h->SetLineColor(color[b]);
          h->SetLineWidth(2);
        }
      }
    }
    sample.cutflow.SetName("candidate_cutflow");
    sample.cutflow.SetTitle(";Selection;Candidates");
    sample.cutflow.SetBins(n_cuts, 0.5, n_cuts + 0.5);
    sample.cutflow.SetDirectory(nullptr);
    for (int i = 0; i < n_cuts; ++i) sample.cutflow.GetXaxis()->SetBinLabel(i + 1, cuts[i]);
  }

  const auto fill_pair = [](Geometry &sample, int mode, int bin, const lambda_ks_jet::JetPair &pair)
  {
    for (int b : {bin, 2})
    {
      sample.h_eta[mode][b].Fill(pair.deta);
      sample.h_phi[mode][b].Fill(pair.dphi);
      sample.h_dr[mode][b].Fill(pair.dr);
      sample.h_map[mode][b].Fill(pair.deta, pair.dphi);
    }
  };
  const auto advance_all = [&](int stage)
  {
    for (auto &sample : histograms) sample.cutflow.Fill(stage);
  };
  Long64_t rows = 0;
  while (reader.Next())
  {
    ++rows;
    advance_all(1);
    if (!lambda_ks_jet::pass_pv(*pvz)) continue;
    if (bc_zero_only && (*bc1 != 0 || *bc2 != 0)) continue;
    advance_all(2);
    if (!(*mass > mass_min && *mass < mass_max)) continue;
    advance_all(3);

    const auto selected = lambda_ks_jet::classify_silicon(*nmvtx1, *nmvtx2, *nintt1, *nintt2);
    Geometry *groups[] = {&histograms[silicon_index(selected)], &histograms[silicon_index(SiliconCategory::Inclusive)]};
    for (auto *sample : groups) sample->cutflow.Fill(4);
    if (!(std::abs(*eta)<1.1) || !std::isfinite(*phi)) continue;
    for (auto *sample : groups) sample->cutflow.Fill(5);
    if (all_pt.GetSize() == 0) continue;
    if (all_index.GetSize() != all_pt.GetSize() || all_pt.GetSize() != all_deta.GetSize() ||
        all_pt.GetSize() != all_dphi.GetSize() || all_pt.GetSize() != all_dr.GetSize())
    {
      Error("plot_v0_jet", "Inconsistent stored all-pairs vectors");
      return false;
    }
    std::size_t best = all_pt.GetSize();
    for (std::size_t i = 0; i < all_pt.GetSize(); ++i)
    {
      const int idx=all_index[i];
      if (idx < 0 || static_cast<std::size_t>(idx) >= jet_eta.GetSize()) throw std::runtime_error("Bad jet index");
      if (!(std::abs(jet_eta[idx]) <= 0.7)) continue;
      if (best == all_pt.GetSize() || all_dr[i] < all_dr[best]) best=i;
      const lambda_ks_jet::JetPair separation{all_deta[i], all_dphi[i], all_dr[i]};
      for (auto *sample : groups) fill_pair(*sample, 0, all_pt[i] <= 10 ? 0 : 1, separation);
    }

    if (best == all_pt.GetSize()) continue;
    for (auto *sample : groups) sample->cutflow.Fill(6);
    const lambda_ks_jet::JetPair nearest{all_deta[best], all_dphi[best], all_dr[best]};
    const int nearest_pt_bin = all_pt[best] <= 10 ? 0 : 1;
    for (auto *sample : groups)
    {
      fill_pair(*sample, 1, nearest_pt_bin, nearest);
      if (nearest.dr < 0.4)
      {
        sample->cutflow.Fill(7);
        ++sample->nearest_0p4;
      }
      if (nearest.dr < 1.0) ++sample->nearest_1p0;
    }
  }
  if (rows != tree.GetEntries())
  {
    Error("plot_v0_jet", "%s: read only %lld of %lld candidates", particle, rows, tree.GetEntries());
    return false;
  }

  gSystem->mkdir(output_dir, true);
  TFile output(Form("%s/matching.root", output_dir), "RECREATE");
  if (output.IsZombie()) return false;
  TNamed selection("selection", Form("jet(run_id,event_id)==V0(runNumber,eventNumber); "
      "abs(primary_vertex_z)<10; BC0=%d; %s_mass>%.3f && %s_mass<%.3f; "
      "scaled trigger OR {12,15,20,21,22,23,32,33,34}; "
      "abs(eta_jet)<=0.7; abs(eta_V0)<1.1; signed jet energy>0; 5<pt<=10, pt>10, pt>5; geometrical plots cover the full deltaR range",
      bc_zero_only, particle, mass_min, particle, mass_max));
  selection.Write();
  TNamed("pv_selection", lambda_ks_jet::kPVSelection).Write();
  TNamed("matching_input", input_file).Write();
  TNamed("matching_tree", tree_name).Write();
  TNamed("input_runs", lambda_ks_jet::format_runs(runs).Data()).Write();
  TNamed("jet_radius", Form("%.1f", jet_radius)).Write();
  for (const auto category : silicon_categories)
  {
    auto &sample = histograms[silicon_index(category)];
    auto &cutflow = sample.cutflow;
    auto &h_eta = sample.h_eta;
    auto &h_phi = sample.h_phi;
    auto &h_dr = sample.h_dr;
    auto &h_map = sample.h_map;
    const char *category_name = silicon_name(category);
    TDirectory *category_dir = output.mkdir(category_name);
    if (!category_dir) return false;
    category_dir->cd();
    const TString figures = TString::Format("%s/%s", output_dir, category_name);
    gSystem->mkdir(figures.Data(), true);
    cutflow.Write();
    TNamed("silicon_category", category_name).Write();
    TCanvas canvas("c_v0_jet", "V0-jet matching", 1000, 750);
    TLatex radius_label;
    radius_label.SetNDC();
    radius_label.SetTextSize(0.04);
    const TString radius_text = TString::Format("Anti-k_{T} R = %.1f, %s", jet_radius, category_name);
    for (int m = 0; m < 2; ++m)
    {
      TCanvas overview(Form("c_%s_%s", particle, mode[m]), "V0-jet matching", 1650, 1500);
      overview.Divide(3, 4);
      for (int b = 0; b < 3; ++b)
      {
        TH1 *plots[] = {&h_eta[m][b], &h_phi[m][b], &h_dr[m][b], &h_map[m][b]};
        for (int v = 0; v < 4; ++v)
        {
          TH1 *h = plots[v];
          const bool is_map = h->GetDimension() == 2;
          const char *option = is_map ? "COLZ" : "hist";
          h->GetXaxis()->SetTitleSize(0.045);
          h->GetYaxis()->SetTitleSize(0.045);
          if (!is_map) h->SetMinimum(0);
          if (is_map && h->GetMaximum() > 0) h->SetMinimum(0.5);
          canvas.cd();
          canvas.SetLeftMargin(0.14);
          canvas.SetBottomMargin(0.14);
          canvas.SetRightMargin(is_map ? 0.17 : 0.06);
          canvas.SetLogz(is_map && h->GetMaximum() > 0);
          h->Draw(option);
          radius_label.DrawLatex(0.16, 0.94, radius_text.Data());
          canvas.SaveAs(Form("%s/%s.png", figures.Data(), h->GetName()));
          draw_matching_overview_pad(overview, v * 3 + b + 1, *h, radius_text, matching_jet_pt_titles[b]);
          category_dir->cd();
          h->Write();
        }
        draw_radial_density(canvas, h_dr[m][b], figures, radius_text, matching_jet_pt_titles[b], category_dir);
      }
      overview.SaveAs(Form("%s/%s_overview.png", figures.Data(), mode[m]));
    }

    std::ofstream summary(Form("%s/summary.txt", figures.Data()));
    summary << "Matched input: " << input_file << "\nMatched tree: " << tree_name
            << "\nJet radius: " << jet_radius << "\n" << selection.GetTitle() << "\nSilicon category: " << category_name << "\n";
    summary << "Runs:";
    for (int run : runs) summary << " " << run;
    summary << "\n";
    for (int i = 0; i < n_cuts; ++i)
      summary << cuts[i] << ": " << static_cast<Long64_t>(cutflow.GetBinContent(i + 1)) << "\n";
    for (int m = 0; m < 2; ++m)
      for (int b = 0; b < 3; ++b)
        summary << mode[m] << " " << group[b] << ": "
                << static_cast<Long64_t>(h_dr[m][b].GetEntries()) << " pairs\n";
    summary << "Wall time [s]: " << timer.RealTime() << "\n";
    summary << particle << "Matches within R < 0.4: " << sample.nearest_0p4 << "\n";
    summary << particle << "Matches within R < 1.0: " << sample.nearest_1p0 << "\n";
    summary.close();
    std::ifstream report(Form("%s/summary.txt", figures.Data()));
    std::cout << report.rdbuf() << std::endl;
  }
  return true;
}

}

// Redraw the density pictures from the existing count histograms.
void plot_v0_jet_delta_r_density(const char *plots_dir, double jet_radius = 0.0)
{
  using namespace lambda_ks_jet;
  const int requested = jet_radius == 0.0 ? 0 : jet_radius_code("plot_v0_jet_delta_r_density", jet_radius);
  if (jet_radius != 0.0 && requested == 0) return;
  gStyle->SetOptStat(0);
  gStyle->SetOptTitle(0);
  TCanvas canvas("c_v0_jet_density", "V0-jet radial density", 1000, 750);
  for (int radius : jet_radii)
  {
    if (requested && radius != requested) continue;
    for (const char *species : {"Kshort", "Lambda0"})
    {
      const TString folder = TString::Format("%s/R%02d/%s", plots_dir, radius, species);
      const TString path = folder + "/matching.root";
      TFile file(path, "READ");
      if (file.IsZombie() || file.TestBit(TFile::kRecovered))
      {
        Error("plot_v0_jet_delta_r_density", "Cannot read %s", path.Data());
        continue;
      }
      for (const auto category : silicon_categories)
      {
        const char *name = silicon_name(category);
        const TString figures = folder + "/" + name;
        const TString radius_text = TString::Format("Anti-k_{T} R = %.1f, %s", radius / 10.0, name);
        gSystem->mkdir(figures, true);
        for (const char *mode : matching_pair_modes)
        {
          for (std::size_t b = 0; b < std::size(matching_jet_pt_groups); ++b)
          {
            const TString key = TString::Format("%s/delta_R_%s_%s", name, mode, matching_jet_pt_groups[b]);
            const auto *counts = file.Get<TH1D>(key);
            if (!counts)
            {
              Error("plot_v0_jet_delta_r_density", "Missing %s in %s", key.Data(), path.Data());
              continue;
            }
            draw_radial_density(canvas, *counts, figures, radius_text, matching_jet_pt_titles[b]);
          }
        }
      }
    }
  }
}

// Redraw the radius comparison from saved per-radius matching histograms.
void plot_v0_jet_radius_comparison(const char *input = lambda_ks_jet::default_dataset,
                                   const char *channel = "both", const char *output_base = nullptr,
                                   bool bc_zero_only = true)
{
  using namespace lambda_ks_jet;
  const TString choice(channel);
  const TString dataset = input_directory(input);
  const TString base = output_base ? TString(output_base) : analysis_directory(dataset, "matching") + "/plots";
  gStyle->SetOptStat(0);
  gStyle->SetOptTitle(0);
  if (choice != "both" && choice != "Kshort" && choice != "Lambda0")
  {
    Error("plot_v0_jet_radius_comparison", "channel must be both, Kshort, or Lambda0");
    return;
  }
  if ((choice == "both" || choice == "Kshort") &&
      !draw_radius_comparison(base, base, "Kshort", "Kshort", bc_zero_only)) return;
  if (choice == "both" || choice == "Lambda0")
    draw_radius_comparison(base, base, "Lambda0", "Lambda", bc_zero_only);
}

// channel: "both", "Kshort", or "Lambda0". A radius of 0 plots every reconstructed radius.
void plot_v0_jet(const char *channel = "both", bool bc_zero_only = true,
                 const char *output_base = nullptr,
                 const char *input = lambda_ks_jet::default_dataset, double jet_radius = 0.0,
                 const char *run_list = nullptr, const char *matching_dir = nullptr)
{
  using namespace lambda_ks_jet;
  const TString choice(channel);
  if (choice != "both" && choice != "Kshort" && choice != "Lambda0")
  {
    Error("plot_v0_jet", "channel must be both, Kshort, or Lambda0");
    return;
  }
  std::vector<int> radii(jet_radii.begin(), jet_radii.end());
  if (jet_radius != 0.0)
  {
    const int radius_code = jet_radius_code("plot_v0_jet", jet_radius);
    if (!radius_code) return;
    radii.assign(1, radius_code);
  }
  const TString dataset = input_directory(input);
  const auto requested = read_run_list("plot_v0_jet", run_list, dataset);
  if (requested.empty()) return;
  const TString pattern = matched_file_pattern(dataset, matching_dir);
  const auto runs = available_runs("plot_v0_jet", {pattern}, requested);
  if (runs.empty()) return;

  gStyle->SetOptStat(0);
  gStyle->SetOptTitle(0);
  gStyle->SetNumberContours(100);
  const TString base = output_base ? TString(output_base) : analysis_directory(dataset, "matching") + "/plots";
  for (int radius_code : radii)
  {
    TString folder = base + TString::Format("/R%02d", radius_code);
    if (!bc_zero_only) folder += "/allBC";
    if ((choice == "both" || choice == "Kshort") &&
        !plot_v0_jet_channel(runs, pattern.Data(), "K_S0", folder + "/Kshort",
                            matched_tree_names[0], bc_zero_only, radius_code)) return;
    if ((choice == "both" || choice == "Lambda0") &&
        !plot_v0_jet_channel(runs, pattern.Data(), "Lambda0", folder + "/Lambda0",
                            matched_tree_names[2], bc_zero_only, radius_code)) return;
  }
  if (jet_radius == 0.0) plot_v0_jet_radius_comparison(input, channel, output_base, bc_zero_only);
}
