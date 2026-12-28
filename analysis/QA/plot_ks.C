#include "../style/DataPanels.h"
#include "../include/merged_run_inputs.h"
#include "../include/v0_candidate_categories.h"

#include <TCanvas.h>
#include <TChain.h>
#include <TError.h>
#include <TFile.h>
#include <TH1D.h>
#include <TH2D.h>
#include <TLatex.h>
#include <TLegend.h>
#include <TLine.h>
#include <TMath.h>
#include <TNamed.h>
#include <TPad.h>
#include <TString.h>
#include <TStyle.h>
#include <TSystem.h>
#include <TTree.h>
#include <TTreeReader.h>
#include <TTreeReaderValue.h>

#include <algorithm>
#include <array>
#include <vector>
#include <cmath>
#include <iostream>

namespace {
void draw_ks_qa(TDirectory &file, const TString &folder, bool oo)
{
  lfplot::candidatePages(file,folder,"ks","K_S0","K^{0}_{S}",
                         "0.470 < m < 0.510 GeV",lambda_ks_jet::v0_pt_edges.data(),oo);
}
}

void plot_ks(const char *input_dir = lambda_ks_jet::default_dataset, const char *run_list = nullptr)
{
  lfplot::init();
  const TString data_dir = lambda_ks_jet::input_directory(input_dir);
  const TString figure_dir = lambda_ks_jet::qa_directory(data_dir, "ks");
  const char *output_dir = figure_dir.Data();
  const TString input_pattern = lambda_ks_jet::file_pattern(data_dir, "pipi");
  const TString likesign_pattern = lambda_ks_jet::file_pattern(data_dir, "pipi_likesign");
  const auto runs = lambda_ks_jet::available_runs("plot_ks", {input_pattern, likesign_pattern},
                                                 lambda_ks_jet::read_run_list("plot_ks", run_list, data_dir));
  if (runs.empty()) return;
  TChain tree("DecayTree"), tree_ls("DecayTree");
  if (!lambda_ks_jet::add_runs(tree, "plot_ks", input_pattern, runs) ||
      !lambda_ks_jet::add_runs(tree_ls, "plot_ks", likesign_pattern, runs)) return;

  TTreeReader reader(&tree);
  TTreeReaderValue<float> pvz(reader, "primary_vertex_z");
  TTreeReaderValue<float> K_S0_mass(reader, "K_S0_mass");
  TTreeReaderValue<float> mother_pv_dca_stddev(reader, "K_S0_PV_DCA_StdDev");
  TTreeReaderValue<float> K_S0_p(reader, "K_S0_p");
  TTreeReaderValue<float> K_S0_pT(reader, "K_S0_pT");
  TTreeReaderValue<float> K_S0_pseudorapidity(reader, "K_S0_pseudorapidity");
  TTreeReaderValue<float> K_S0_phi(reader, "K_S0_phi");
  TTreeReaderValue<float> K_S0_DIRA(reader, "K_S0_DIRA");
  TTreeReaderValue<float> K_S0_decayLength(reader, "K_S0_decayLength");
  TTreeReaderValue<float> trackpv_dcaxy1(reader, "track_1_PV_DCA_xy");
  TTreeReaderValue<float> trackpv_dcaxy2(reader, "track_2_PV_DCA_xy");
  TTreeReaderValue<float> chisq1(reader, "track_1_chi2");
  TTreeReaderValue<float> chisq2(reader, "track_2_chi2");
  TTreeReaderValue<unsigned int> ndof1(reader, "track_1_nDoF");
  TTreeReaderValue<unsigned int> ndof2(reader, "track_2_nDoF");
  TTreeReaderValue<float> pairdca(reader, "track_1_track_2_DCA");
  TTreeReaderValue<float> pairdcaxy(reader, "track_1_track_2_DCA_xy");
  TTreeReaderValue<int> bc1(reader, "track_1_bunch_crossing");
  TTreeReaderValue<int> bc2(reader, "track_2_bunch_crossing");
  TTreeReaderValue<unsigned int> nmvtx1(reader, "track_1_MVTX_nHits");
  TTreeReaderValue<unsigned int> nmvtx2(reader, "track_2_MVTX_nHits");
  TTreeReaderValue<unsigned int> nintt1(reader, "track_1_INTT_nHits");
  TTreeReaderValue<unsigned int> nintt2(reader, "track_2_INTT_nHits");
  TTreeReaderValue<unsigned int> ntpc1(reader, "track_1_TPC_nHits");
  TTreeReaderValue<unsigned int> ntpc2(reader, "track_2_TPC_nHits");

  TTreeReader reader_ls(&tree_ls);
  TTreeReaderValue<float> pvz_ls(reader_ls, "primary_vertex_z");
  TTreeReaderValue<float> K_S0_mass_ls(reader_ls, "K_S0_mass");
  TTreeReaderValue<float> mother_pv_dca_stddev_ls(reader_ls, "K_S0_PV_DCA_StdDev");
  TTreeReaderValue<float> K_S0_p_ls(reader_ls, "K_S0_p");
  TTreeReaderValue<float> K_S0_pT_ls(reader_ls, "K_S0_pT");
  TTreeReaderValue<float> K_S0_pseudorapidity_ls(reader_ls, "K_S0_pseudorapidity");
  TTreeReaderValue<float> K_S0_phi_ls(reader_ls, "K_S0_phi");
  TTreeReaderValue<float> K_S0_DIRA_ls(reader_ls, "K_S0_DIRA");
  TTreeReaderValue<float> K_S0_decayLength_ls(reader_ls, "K_S0_decayLength");
  TTreeReaderValue<float> trackpv_dcaxy1_ls(reader_ls, "track_1_PV_DCA_xy");
  TTreeReaderValue<float> trackpv_dcaxy2_ls(reader_ls, "track_2_PV_DCA_xy");
  TTreeReaderValue<float> chisq1_ls(reader_ls, "track_1_chi2");
  TTreeReaderValue<float> chisq2_ls(reader_ls, "track_2_chi2");
  TTreeReaderValue<unsigned int> ndof1_ls(reader_ls, "track_1_nDoF");
  TTreeReaderValue<unsigned int> ndof2_ls(reader_ls, "track_2_nDoF");
  TTreeReaderValue<float> pairdca_ls(reader_ls, "track_1_track_2_DCA");
  TTreeReaderValue<float> pairdcaxy_ls(reader_ls, "track_1_track_2_DCA_xy");
  TTreeReaderValue<int> bc1_ls(reader_ls, "track_1_bunch_crossing");
  TTreeReaderValue<int> bc2_ls(reader_ls, "track_2_bunch_crossing");
  TTreeReaderValue<unsigned int> nmvtx1_ls(reader_ls, "track_1_MVTX_nHits");
  TTreeReaderValue<unsigned int> nmvtx2_ls(reader_ls, "track_2_MVTX_nHits");
  TTreeReaderValue<unsigned int> nintt1_ls(reader_ls, "track_1_INTT_nHits");
  TTreeReaderValue<unsigned int> nintt2_ls(reader_ls, "track_2_INTT_nHits");
  TTreeReaderValue<unsigned int> ntpc1_ls(reader_ls, "track_1_TPC_nHits");
  TTreeReaderValue<unsigned int> ntpc2_ls(reader_ls, "track_2_TPC_nHits");

  using Category = lambda_ks_jet::SiliconCategory;
  using lambda_ks_jet::classify_silicon;

  struct Histograms
  {
    TH1D one_dimensional[12];
    TH2D two_dimensional[7];
  };
  const auto make_histograms = [](const char *suffix)
  {
    Histograms histograms = {
        {
            {Form("K_S0_mass_%s", suffix), "K_S0_mass;M_{#pi^{+}#pi^{-}} (GeV);Candidates", 200, 0.4, 0.6},
            {Form("K_S0_p_%s", suffix), "K_S0_p;p (GeV);Candidates", 200, 0, 10},
            {Form("K_S0_pT_%s", suffix), "K_S0_pT;p_{T} (GeV);Candidates", 200, 0, 10},
            {Form("K_S0_pseudorapidity_%s", suffix), "K_S0_pseudorapidity;#eta;Candidates", 200, -1.5, 1.5},
            {Form("K_S0_phi_%s", suffix), "K_S0_phi;#phi (rad);Candidates", 200, -TMath::Pi(), TMath::Pi()},
            {Form("K_S0_decayLength_%s", suffix), "K_S0_decayLength;Decay Length (cm);Candidates", 200, 0, 10},
            {Form("K_S0_DIRA_%s", suffix), "K_S0_DIRA;DIRA;Candidates", 200, -1, 1},
            {Form("K_S0_pairDCA_%s", suffix), "K_S0_pairDCA;pairDCA (cm);Candidates", 200, 0, 1},
            {Form("K_S0_pairDCAxy_%s", suffix), "K_S0_pairDCAxy;pairDCAxy (cm);Candidates", 200, 0, 1},
            {Form("K_S0_track1PV_DCAxy_%s", suffix), "K_S0_track1PV_DCAxy;track1PV_DCAxy (cm);Candidates", 200, 0, 2},
            {Form("K_S0_track2PV_DCAxy_%s", suffix), "K_S0_track2PV_DCAxy;track2PV_DCAxy (cm);Candidates", 200, 0, 2},
            {Form("K_S0_PV_DCA_StdDev_%s", suffix), ";Mother PV DCA StdDev;Candidates", 200, 0, 1000}
        },
        {
            {Form("K_S0_mass_vs_pT_%s", suffix), "K_S0_mass;K_{S}^{0} p_{T} (GeV);M_{#pi^{+}#pi^{-}} (GeV);Candidates", 50, 0, 5, 50, 0.46, 0.54},
            {Form("K_S0_mass_vs_eta_%s", suffix), "K_S0_mass;K_{S}^{0} #eta;M_{#pi^{+}#pi^{-}} (GeV);Candidates", 50, -1.5, 1.5, 50, 0.46, 0.54},
            {Form("K_S0_mass_vs_phi_%s", suffix), "K_S0_mass;K_{S}^{0} #phi (rad);M_{#pi^{+}#pi^{-}} (GeV);Candidates", 50, -TMath::Pi(), TMath::Pi(), 50, 0.46, 0.54},
            {Form("K_S0_mass_vs_decayLength_%s", suffix), "K_S0_mass;K_{S}^{0} decay Length (cm);M_{#pi^{+}#pi^{-}} (GeV);Candidates", 50, 0, 10, 50, 0.46, 0.54},
            {Form("K_S0_mass_vs_pairDCA_%s", suffix), "K_S0_mass;pair DCA (cm);M_{#pi^{+}#pi^{-}} (GeV);Candidates", 50, 0, 1, 50, 0.46, 0.54},
            {Form("K_S0_mass_vs_pairDCAxy_%s", suffix), "K_S0_mass;2D pair DCA (cm);M_{#pi^{+}#pi^{-}} (GeV);Candidates", 50, 0, 1, 50, 0.46, 0.54},
            {Form("K_S0_mass_vs_PV_DCA_StdDev_%s", suffix), ";Mother PV DCA StdDev;M_{#pi^{+}#pi^{-}} (GeV);Candidates", 100, 0, 1000, 200, 0.40, 0.60}
        }
    };
    for (auto &h : histograms.one_dimensional) h.SetDirectory(nullptr);
    for (auto &h : histograms.two_dimensional) h.SetDirectory(nullptr);
    return histograms;
  };

  struct CategoryHistograms
  {
    const char *name;
    Histograms opposite_sign;
    Histograms like_sign;
  };
  const auto make_category = [&make_histograms](const char *name)
  {
    const TString like_sign_suffix = TString::Format("%s_ls", name);
    return CategoryHistograms{name, make_histograms(name), make_histograms(like_sign_suffix.Data())};
  };
  auto matched = make_category("match");

  TH1D hist_mass_match_pTbins[] = {
      {"K_S0_mass_match_bin0", "K_S0_mass;M_{#pi^{+}#pi^{-}} (GeV);Candidates", 200, 0.4, 0.6},
      {"K_S0_mass_match_bin1", "K_S0_mass;M_{#pi^{+}#pi^{-}} (GeV);Candidates", 200, 0.4, 0.6},
      {"K_S0_mass_match_bin2", "K_S0_mass;M_{#pi^{+}#pi^{-}} (GeV);Candidates", 200, 0.4, 0.6},
      {"K_S0_mass_match_bin3", "K_S0_mass;M_{#pi^{+}#pi^{-}} (GeV);Candidates", 200, 0.4, 0.6},
      {"K_S0_mass_match_bin4", "K_S0_mass;M_{#pi^{+}#pi^{-}} (GeV);Candidates", 200, 0.4, 0.6},
      {"K_S0_mass_match_bin5", "K_S0_mass;M_{#pi^{+}#pi^{-}} (GeV);Candidates", 200, 0.4, 0.6},
      {"K_S0_mass_match_bin6", "K_S0_mass;M_{#pi^{+}#pi^{-}} (GeV);Candidates", 200, 0.4, 0.6},
      {"K_S0_mass_match_bin7", "K_S0_mass;M_{#pi^{+}#pi^{-}} (GeV);Candidates", 200, 0.4, 0.6},
    };
  for (auto &h : hist_mass_match_pTbins)
  {
    h.SetDirectory(nullptr);
  }

  TH1D hist_mass_match_ls_pTbins[] = {
      {"K_S0_mass_match_ls_bin0", "K_S0_mass;M_{#pi^{+}#pi^{-}} (GeV);Candidates", 200, 0.4, 0.6},
      {"K_S0_mass_match_ls_bin1", "K_S0_mass;M_{#pi^{+}#pi^{-}} (GeV);Candidates", 200, 0.4, 0.6},
      {"K_S0_mass_match_ls_bin2", "K_S0_mass;M_{#pi^{+}#pi^{-}} (GeV);Candidates", 200, 0.4, 0.6},
      {"K_S0_mass_match_ls_bin3", "K_S0_mass;M_{#pi^{+}#pi^{-}} (GeV);Candidates", 200, 0.4, 0.6},
      {"K_S0_mass_match_ls_bin4", "K_S0_mass;M_{#pi^{+}#pi^{-}} (GeV);Candidates", 200, 0.4, 0.6},
      {"K_S0_mass_match_ls_bin5", "K_S0_mass;M_{#pi^{+}#pi^{-}} (GeV);Candidates", 200, 0.4, 0.6},
      {"K_S0_mass_match_ls_bin6", "K_S0_mass;M_{#pi^{+}#pi^{-}} (GeV);Candidates", 200, 0.4, 0.6},
      {"K_S0_mass_match_ls_bin7", "K_S0_mass;M_{#pi^{+}#pi^{-}} (GeV);Candidates", 200, 0.4, 0.6},
    };
  for (auto &h : hist_mass_match_ls_pTbins)
  {
    h.SetDirectory(nullptr);
  }

  Long64_t n_read = 0, n_bc0 = 0, n_selected = 0;
  while (reader.Next())
  {
    ++n_read;
    if (*bc1 != 0 || *bc2 != 0) continue;
    ++n_bc0;
    if (!lambda_ks_jet::pass_pv(*pvz)) continue;
    if (!(std::abs(*K_S0_pseudorapidity) < 1.1)) continue;

    const Category category = classify_silicon(*nmvtx1, *nmvtx2, *nintt1, *nintt2);
    const bool in_signal_window = *K_S0_mass > 0.47 && *K_S0_mass < 0.51;
    if (category == Category::Match && in_signal_window) ++n_selected;

    if (category == Category::Match)
    {
      auto &histograms = matched.opposite_sign;
      histograms.one_dimensional[0].Fill(*K_S0_mass);
      histograms.two_dimensional[0].Fill(*K_S0_pT, *K_S0_mass);
      histograms.two_dimensional[1].Fill(*K_S0_pseudorapidity, *K_S0_mass);
      histograms.two_dimensional[2].Fill(*K_S0_phi, *K_S0_mass);
      histograms.two_dimensional[3].Fill(*K_S0_decayLength, *K_S0_mass);
      histograms.two_dimensional[4].Fill(*pairdca, *K_S0_mass);
      histograms.two_dimensional[5].Fill(*pairdcaxy, *K_S0_mass);
      if (std::isfinite(*mother_pv_dca_stddev)) histograms.two_dimensional[6].Fill(*mother_pv_dca_stddev, *K_S0_mass);

      if (in_signal_window)
      {
        if (std::isfinite(*K_S0_p)) histograms.one_dimensional[1].Fill(*K_S0_p);
        if (std::isfinite(*K_S0_pT)) histograms.one_dimensional[2].Fill(*K_S0_pT);
        if (std::isfinite(*K_S0_pseudorapidity)) histograms.one_dimensional[3].Fill(*K_S0_pseudorapidity);
        if (std::isfinite(*K_S0_phi)) histograms.one_dimensional[4].Fill(*K_S0_phi);
        if (std::isfinite(*K_S0_decayLength)) histograms.one_dimensional[5].Fill(*K_S0_decayLength);
        if (std::isfinite(*K_S0_DIRA)) histograms.one_dimensional[6].Fill(*K_S0_DIRA);
        if (std::isfinite(*pairdca)) histograms.one_dimensional[7].Fill(*pairdca);
        if (std::isfinite(*pairdcaxy)) histograms.one_dimensional[8].Fill(*pairdcaxy);
        if (std::isfinite(*trackpv_dcaxy1)) histograms.one_dimensional[9].Fill(*trackpv_dcaxy1);
        if (std::isfinite(*trackpv_dcaxy2)) histograms.one_dimensional[10].Fill(*trackpv_dcaxy2);
        if (std::isfinite(*mother_pv_dca_stddev)) histograms.one_dimensional[11].Fill(*mother_pv_dca_stddev);
      }
      const int bin = lambda_ks_jet::v0_pt_bin(*K_S0_pT);
      if (bin >= 0) hist_mass_match_pTbins[bin].Fill(*K_S0_mass);
    }
  }
  if (n_read != tree.GetEntries())
  {
    Error("plot_ks", "Read only %lld of %lld candidates", n_read, tree.GetEntries());
    return;
  }

  Long64_t n_read_ls = 0, n_bc0_ls = 0, n_selected_ls = 0;
  while (reader_ls.Next())
  {
    ++n_read_ls;
    if (*bc1_ls != 0 || *bc2_ls != 0) continue;
    ++n_bc0_ls;
    if (!lambda_ks_jet::pass_pv(*pvz_ls)) continue;
    if (!(std::abs(*K_S0_pseudorapidity_ls) < 1.1)) continue;

    const Category category = classify_silicon(*nmvtx1_ls, *nmvtx2_ls, *nintt1_ls, *nintt2_ls);
    const bool in_signal_window = *K_S0_mass_ls > 0.47 && *K_S0_mass_ls < 0.51;
    if (category == Category::Match && in_signal_window) ++n_selected_ls;

    if (category == Category::Match)
    {
      auto &histograms = matched.like_sign;
      histograms.one_dimensional[0].Fill(*K_S0_mass_ls);
      histograms.two_dimensional[0].Fill(*K_S0_pT_ls, *K_S0_mass_ls);
      histograms.two_dimensional[1].Fill(*K_S0_pseudorapidity_ls, *K_S0_mass_ls);
      histograms.two_dimensional[2].Fill(*K_S0_phi_ls, *K_S0_mass_ls);
      histograms.two_dimensional[3].Fill(*K_S0_decayLength_ls, *K_S0_mass_ls);
      histograms.two_dimensional[4].Fill(*pairdca_ls, *K_S0_mass_ls);
      histograms.two_dimensional[5].Fill(*pairdcaxy_ls, *K_S0_mass_ls);
      if (std::isfinite(*mother_pv_dca_stddev_ls)) histograms.two_dimensional[6].Fill(*mother_pv_dca_stddev_ls, *K_S0_mass_ls);

      if (in_signal_window)
      {
        if (std::isfinite(*K_S0_p_ls)) histograms.one_dimensional[1].Fill(*K_S0_p_ls);
        if (std::isfinite(*K_S0_pT_ls)) histograms.one_dimensional[2].Fill(*K_S0_pT_ls);
        if (std::isfinite(*K_S0_pseudorapidity_ls)) histograms.one_dimensional[3].Fill(*K_S0_pseudorapidity_ls);
        if (std::isfinite(*K_S0_phi_ls)) histograms.one_dimensional[4].Fill(*K_S0_phi_ls);
        if (std::isfinite(*K_S0_decayLength_ls)) histograms.one_dimensional[5].Fill(*K_S0_decayLength_ls);
        if (std::isfinite(*K_S0_DIRA_ls)) histograms.one_dimensional[6].Fill(*K_S0_DIRA_ls);
        if (std::isfinite(*pairdca_ls)) histograms.one_dimensional[7].Fill(*pairdca_ls);
        if (std::isfinite(*pairdcaxy_ls)) histograms.one_dimensional[8].Fill(*pairdcaxy_ls);
        if (std::isfinite(*trackpv_dcaxy1_ls)) histograms.one_dimensional[9].Fill(*trackpv_dcaxy1_ls);
        if (std::isfinite(*trackpv_dcaxy2_ls)) histograms.one_dimensional[10].Fill(*trackpv_dcaxy2_ls);
        if (std::isfinite(*mother_pv_dca_stddev_ls)) histograms.one_dimensional[11].Fill(*mother_pv_dca_stddev_ls);
      }
      const int bin = lambda_ks_jet::v0_pt_bin(*K_S0_pT_ls);
      if (bin >= 0) hist_mass_match_ls_pTbins[bin].Fill(*K_S0_mass_ls);
    }
  }
  if (n_read_ls != tree_ls.GetEntries())
  {
    Error("plot_ks", "Read only %lld of %lld candidates", n_read_ls, tree_ls.GetEntries());
    return;
  }

  gStyle->SetOptStat(0);
  gStyle->SetOptTitle(0);
  gSystem->mkdir(output_dir, true);
  TFile output(Form("%s/ks_histograms.root", output_dir), "RECREATE");
  if (output.IsZombie()) return;
  TNamed("pv_selection", lambda_ks_jet::kPVSelection).Write();
  TNamed("v0_selection", "both BC0 and abs(eta_V0)<1.1; abs(primary_vertex_z)<10").Write();
  TNamed("input_directory", data_dir.Data()).Write();
  TNamed("input_runs", lambda_ks_jet::format_runs(runs).Data()).Write();


  std::cout << "Candidates read: " << n_read << ", BC0: " << n_bc0
            << ", BC0 + PV z + eta + mass window: " << n_selected << '\n';

  for (auto *set : {&matched.opposite_sign,&matched.like_sign}) {
      for (auto &h : set->one_dimensional) h.Write();
      for (auto &h : set->two_dimensional) h.Write();
    }
  for (auto &h : hist_mass_match_pTbins) h.Write();
  for (auto &h : hist_mass_match_ls_pTbins) h.Write();
  output.Flush();
  draw_ks_qa(output,figure_dir,lambda_ks_jet::is_run3oo(data_dir));
}
