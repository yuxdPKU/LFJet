#include "../style/LFJetStyle.h"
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
    "5 < p_{T}^{jet} #leq 10 GeV", "p_{T}^{jet} > 10 GeV", "p_{T}^{jet} > 5 GeV"};
constexpr const char *matching_pair_modes[] = {"all_pairs", "nearest"};
constexpr const char *matching_jet_pt_groups[] = {"pt5_10", "pt10_inf", "pt5_inf"};

// Histogram filling is independent of the drawing code below. The event loop
// and the cached-histogram path use the same axis, label and density routines.
struct MatchingLabels
{
  bool ks;
  const char *category;
  const char *mode;
  double radius;
  bool bc0;
  bool oo;

  TString selection() const
  {
    const TString silicon = TString(category) == "match" ? "Silicon matched" :
                           TString(category) == "unmatch" ? "Silicon unmatched" :
                           TString(category) == "mix" ? "Mixed silicon" : "All silicon categories";
    return silicon + (bc0 ? ", BC0" : ", all crossings");
  }
  TString pair() const
  {
    return TString(ks ? "K^{0}_{S}" : "#Lambda + #bar{#Lambda}") +
           (TString(mode) == "nearest" ? ", nearest jet" : ", all pairs");
  }
  TString collision() const
  {
    return oo ? "O+O, #sqrt{s_{NN}} = 200 GeV" : "p+p, #sqrt{s} = 200 GeV";
  }
  TString window() const
  {
    return ks ? "0.475 < m < 0.512 GeV" : "1.110 < m < 1.122 GeV";
  }
};

void angular_text(double x, double y, const TString &value, double size, int align = 12)
{
  TLatex t;
  t.SetNDC();
  t.SetTextFont(42);
  t.SetTextSize(size);
  t.SetTextAlign(align);
  t.DrawLatex(x, y, value);
}

void angular_header(const MatchingLabels &info, int bin, bool map = false)
{
  // The 1D frame reserves headroom above all points and error bars. A COLZ
  // panel uses a compact external caption to keep its full map unobstructed.
  const double x = map ? .155 : gPad->GetLeftMargin() + .030;
  const double y = map ? .96 : .899, right = map ? .951 : .918;
  const double step = .054;
  angular_text(x, y, "#it{#bf{sPHENIX}} Internal", .042);
  angular_text(x, y-step, info.collision(), .035);
  angular_text(x, y-2*step, info.selection(), .032);
  angular_text(right, y, info.pair(), .036, 32);
  const TString radius = info.radius > 0 ? TString::Format("R = %.1f, ", info.radius) : "";
  angular_text(right, y-step, radius + matching_jet_pt_titles[bin], .033, 32);
  angular_text(right, y-2*step, info.window(), .032, 32);
}

double upper_edge(const TH1 &h)
{
  double high = 0;
  for (int i = 1; i <= h.GetNbinsX(); ++i)
    high = std::max(high, h.GetBinContent(i) + h.GetBinError(i));
  return high;
}

void angular_axes(TH1 &h, bool overview)
{
  const TString name = h.GetName();
  const bool map = h.GetDimension() == 2;
  const double w = h.GetXaxis()->GetBinWidth(1);
  h.SetStats(false);
  h.SetTitle("");
  h.GetXaxis()->SetTitle(name.BeginsWith("delta_eta") ? "#Delta#eta" :
                         name.BeginsWith("delta_phi") ? "#Delta#phi [rad]" : "#DeltaR");
  h.GetYaxis()->SetTitle(map ? "#Delta#phi [rad]" : name.EndsWith("_density") ?
                         "Pairs per unit angular area" : name.BeginsWith("delta_phi") ?
                         "Pairs / (#pi/25 rad)" : Form("Pairs / %.4g", w));
  for (auto *a : {h.GetXaxis(), h.GetYaxis()})
  {
    a->SetTitleSize(overview ? .055 : .047);
    a->SetLabelSize(overview ? .049 : .042);
    a->SetTitleOffset(overview ? 1.20 : 1.35);
    a->SetTitleFont(42);
    a->SetLabelFont(42);
    a->SetNdivisions(505);
    a->CenterTitle();
  }
  // Leave room for the fifth digit before ROOT switches to scientific notation.
  if (!map && (overview || upper_edge(h)*1.44 >= 9500.))
    h.GetYaxis()->SetTitleOffset(overview ? 1.56 : 1.68);
  if (map)
  {
    h.GetZaxis()->SetLabelSize(overview ? .046 : .039);
    h.GetZaxis()->SetTitle("Pairs / bin");
    h.GetZaxis()->SetTitleOffset(1.28);
    h.GetZaxis()->SetTitleSize(overview ? .049 : .041);
    if (h.GetMaximum() > 0)
    {
      h.SetMinimum(.5);
      h.SetMaximum(std::max(1.5, h.GetMaximum() * 1.03));
    }
  }
  else
  {
    h.SetMinimum(0);
    const double peak = upper_edge(h);
    h.SetMaximum(peak > 0 ? peak * (overview ? 1.14 : 1.44) : 1.);
    h.SetMarkerStyle(20);
    h.SetMarkerColor(kBlack);
    h.SetLineColor(kBlack);
    h.SetLineWidth(2);
    h.SetMarkerSize(overview ? .83 : 1.17);
  }
}

void finish_matching_plot(TCanvas &c, const TString &name)
{
  c.cd();
  c.Modified();
  c.Update();
  c.Print(name);
}

void draw_pair_hist(TCanvas &single, TCanvas *overview, const TH1 &src,
                    const MatchingLabels &info, int bin, int row, const TString &folder)
{
  const bool map = src.GetDimension() == 2;
  const int index = row * 3 + bin;
  for (int panel = 0; panel < (overview ? 2 : 1); ++panel)
  {
    if (panel) overview->cd(index+1);
    else {single.cd(); single.Clear();}
    const double left = panel ? .199 : (!map && upper_edge(src)*1.44 >= 9500. ? .187 : .158);
    gPad->SetMargin(left, map ? .205 : .052,
                    panel ? .173 : .157, panel ? .127 : map ? .196 : .05);
    gPad->SetTicks(1,1);
    gPad->SetLogz(map && src.GetMaximum() > 0);
    // Copying keeps the original histograms and all stored errors intact.
    auto *h = src.DrawCopy(map ? "COLZ" : "E1 X0", "");
    if (map) h->GetListOfFunctions()->Clear();
    angular_axes(*h, panel);
    if (panel)
      angular_text(.295, .943, Form("(%c)   %s", 'a'+index, matching_jet_pt_titles[bin]), .051);
    else
      angular_header(info,bin,map);
    if (!src.GetEntries()) angular_text(.50,.42,"No pairs",.041,22);
    gPad->RedrawAxis();
    gPad->Modified();
    if (!panel) finish_matching_plot(single,folder+"/"+src.GetName()+".png");
  }
}

void matching_overview(TCanvas &c, const MatchingLabels &info)
{
  c.cd();
  angular_text(.062,.966,"#it{#bf{sPHENIX}} Internal",.030);
  angular_text(.062,.925,info.collision(),.025);
  angular_text(.947,.966,info.pair()+Form(",  R = %.1f",info.radius),.026,32);
  angular_text(.947,.925,info.selection()+",  "+info.window(),.022,32);
  angular_text(.062,.886,"|#eta_{jet}| #leq 0.7,  |#eta_{V^{0}}| < 1.1,  |z_{PV}| < 10 cm",.021);
  angular_text(.947,.886,"Statistical uncertainties only",.021,32);
  for (int i=0; i<12; ++i)
  {
    const double x = (i%3)/3., y = .858 - (i/3)*.214;
    auto *p = new TPad(Form("panel%d",i),"",x,y-.214,x+1./3.,y);
    p->SetNumber(i+1);
    p->Draw();
  }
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
                         const MatchingLabels &info, int b, TDirectory *output = nullptr)
{
  const auto density = radial_density(counts);
  draw_pair_hist(canvas, nullptr, *density, info, b, 4, folder);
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

  const int colors[] = {kBlack,TColor::GetColor("#155bb1"),TColor::GetColor("#c73023"),
                        TColor::GetColor("#007e5c"),TColor::GetColor("#813e95"),
                        TColor::GetColor("#9a5a00"),TColor::GetColor("#0098ba")};
  const int markers[] = {20, 25, 22, 27, 23, 28, 26};
  TString root = output_base + "/radius_comparison";
  if (!bc_zero_only) root += "/allBC";
  for (const auto category : {SiliconCategory::Match})
  {
    const char *category_name = silicon_name(category);
    const TString folder = root + "/" + output_species;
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
        angular_axes(*histogram, false);
        histogram->SetMarkerStyle(markers[index]);
        histogram->SetMarkerColor(colors[index]);
        histogram->SetLineColor(colors[index]);
        largest = std::max(largest, upper_edge(*histogram));
      }

      TCanvas canvas("c_jet_radius_comparison", "V0-jet radius comparison", 960, 800);
      canvas.SetCanvasSize(960,800);
      canvas.SetMargin(.192,.052,.157,.05);
      auto *axis = histograms.front();
      axis->GetYaxis()->SetTitleOffset(1.66);
      axis->SetMaximum(largest > 0 ? 1.83*largest : 1.);
      axis->Draw("AXIS");
      const MatchingLabels info{TString(source_species)=="Kshort",category_name,mode,0.,
                                bc_zero_only,is_run3oo(source_base)};
      angular_header(info,2);
      TLegend legend(.186,.637,.934,.747);
      legend.SetBorderSize(0);
      legend.SetFillStyle(0);
      legend.SetTextFont(42);
      legend.SetTextSize(.032);
      legend.SetNColumns(4);
      for (std::size_t i=0; i<histograms.size(); ++i)
        legend.AddEntry(histograms[i],Form("R = %.1f",jet_radii[i]/10.),"pe");
      legend.Draw();
      for (auto it=histograms.rbegin(); it!=histograms.rend(); ++it) (*it)->Draw("E1 X0 SAME");
      canvas.RedrawAxis();
      finish_matching_plot(canvas,folder+"/"+name+".png");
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
  using lambda_ks_jet::silicon_name;

  struct Geometry
  {
    TH1D h_eta[2][3], h_phi[2][3], h_dr[2][3], cutflow;
    TH2D h_map[2][3];
    Long64_t nearest_0p4 = 0, nearest_1p0 = 0;
  };
  Geometry matched;
  const char *cuts[] = {"Joined & triggered input", "PV z and crossing selection", "Mass window", "Silicon category",
                        "Finite V0 angles", "Eligible jet of this radius", "Nearest dR<0.4"};
  constexpr int n_cuts = 7;
  {
    auto &sample = matched;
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
        h_phi[m][b].SetTitle(title + ";#Delta#phi = #phi_{V^{0}} - #phi_{jet} [rad];Pairs");
        h_phi[m][b].SetBins(50, -TMath::Pi(), TMath::Pi());
        h_dr[m][b].SetName("delta_R_" + suffix);
        h_dr[m][b].SetTitle(title + ";#Delta R;Pairs");
        h_dr[m][b].SetBins(120, 0, 6);
        h_map[m][b].SetName("delta_eta_phi_" + suffix);
        h_map[m][b].SetTitle(title + ";#Delta#eta;#Delta#phi [rad];Pairs");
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
    matched.cutflow.Fill(stage);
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
    if (selected != SiliconCategory::Match) continue;
    matched.cutflow.Fill(4);
    if (!(std::abs(*eta)<1.1) || !std::isfinite(*phi)) continue;
    matched.cutflow.Fill(5);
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
      fill_pair(matched, 0, all_pt[i] <= 10 ? 0 : 1, separation);
    }

    if (best == all_pt.GetSize()) continue;
    matched.cutflow.Fill(6);
    const lambda_ks_jet::JetPair nearest{all_deta[best], all_dphi[best], all_dr[best]};
    const int nearest_pt_bin = all_pt[best] <= 10 ? 0 : 1;
    {
      fill_pair(matched, 1, nearest_pt_bin, nearest);
      if (nearest.dr < 0.4)
      {
        matched.cutflow.Fill(7);
        ++matched.nearest_0p4;
      }
      if (nearest.dr < 1.0) ++matched.nearest_1p0;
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
  for (const auto category : {SiliconCategory::Match})
  {
    auto &sample = matched;
    auto &cutflow = sample.cutflow;
    auto &h_eta = sample.h_eta;
    auto &h_phi = sample.h_phi;
    auto &h_dr = sample.h_dr;
    auto &h_map = sample.h_map;
    const char *category_name = silicon_name(category);
    TDirectory *category_dir = output.mkdir(category_name);
    if (!category_dir) return false;
    category_dir->cd();
    const TString figures = output_dir;
    gSystem->mkdir(figures.Data(), true);
    cutflow.Write();
    TNamed("silicon_category", category_name).Write();
    TCanvas canvas("c_v0_jet", "V0-jet matching", 840, 728);
    canvas.SetCanvasSize(840,728);
    for (int m = 0; m < 2; ++m)
    {
      const MatchingLabels info{is_ks,category_name,mode[m],jet_radius,bc_zero_only,
                                lambda_ks_jet::is_run3oo(input_file)};
      TCanvas overview(Form("c_%s_%s",particle,mode[m]),"V0-jet matching",1800,2110);
      overview.SetCanvasSize(1800,2110);
      matching_overview(overview,info);
      for (int b=0; b<3; ++b)
      {
        TH1 *plots[] = {&h_eta[m][b], &h_phi[m][b], &h_dr[m][b], &h_map[m][b]};
        for (int v=0; v<4; ++v)
        {
          draw_pair_hist(canvas,&overview,*plots[v],info,b,v,figures);
          category_dir->cd();
          plots[v]->Write();
        }
        draw_radial_density(canvas,h_dr[m][b],figures,info,b,category_dir);
      }
      finish_matching_plot(overview,figures+"/"+mode[m]+"_overview.png");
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
  lfplot::init();
  TCanvas canvas("c_v0_jet_density", "V0-jet radial density", 840, 728);
  canvas.SetCanvasSize(840,728);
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
      for (const auto category : {SiliconCategory::Match})
      {
        const char *name = silicon_name(category);
        const TString figures = folder;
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
            const MatchingLabels info{TString(species)=="Kshort",name,mode,radius/10.,true,is_run3oo(plots_dir)};
            draw_radial_density(canvas,*counts,figures,info,b);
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
  lfplot::init();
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

  lfplot::init();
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
