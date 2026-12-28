#include "../style/DataPanels.h"
#include "../include/v0_candidate_categories.h"
#include "../include/merged_run_inputs.h"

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
void draw_lambda_qa(TDirectory &file, const TString &folder, bool oo)
{
  for (TString sp : {"Lambda0","Lambda","LambdaBar"}) {
    const TString out=sp=="Lambda0"?folder:folder+"/"+sp;
    const char *label=sp=="Lambda0"?"#Lambda + #bar{#Lambda}":sp=="Lambda"?"#Lambda":"#bar{#Lambda}";
    lfplot::candidatePages(file,out,"lambda",sp,label,"1.108 < m < 1.120 GeV",
                           lambda_ks_jet::v0_pt_edges.data(),oo);
  }
  {
    const TString cat = "match";
    std::vector<TH1*> h;
    for (TString sp : {"Lambda0","Lambda","LambdaBar"})
      h.push_back(lfplot::hist(file,sp+"_mass_"+cat));
    TCanvas c("species","",1020,800);
    lfplot::series(h);
    lfplot::stamp(oo);
    lfplot::note(.925,.894,lfplot::categoryTitle(cat),.04,32);
    lfplot::note(.925,.832,"BC0, |#eta| < 1.1, |z_{PV}| < 10 cm",.035,32);
    lfplot::key(h,{"#Lambda + #bar{#Lambda}","#Lambda","#bar{#Lambda}"},.19,.717,.91,.79,.037,3);
    lfplot::save(c,folder+"/lambda_mass_species.png");
  }
}
}

void plot_lambda(const char *input_dir = lambda_ks_jet::default_dataset, const char *run_list = nullptr)
{
  lfplot::init();
  const TString data_dir = lambda_ks_jet::input_directory(input_dir);
  const TString figure_dir = lambda_ks_jet::qa_directory(data_dir, "lambda");
  const char *output_dir = figure_dir.Data();
  const TString input_pattern = lambda_ks_jet::file_pattern(data_dir, "ppi");
  const TString likesign_pattern = lambda_ks_jet::file_pattern(data_dir, "ppi_likesign");
  const auto runs = lambda_ks_jet::available_runs("plot_lambda", {input_pattern, likesign_pattern},
                                                 lambda_ks_jet::read_run_list("plot_lambda", run_list, data_dir));
  if (runs.empty()) return;
  TChain tree("DecayTree"), tree_ls("DecayTree");
  if (!lambda_ks_jet::add_runs(tree, "plot_lambda", input_pattern, runs) ||
      !lambda_ks_jet::add_runs(tree_ls, "plot_lambda", likesign_pattern, runs)) return;

  TTreeReader reader(&tree);
  TTreeReaderValue<float> pvz(reader, "primary_vertex_z");
  TTreeReaderValue<float> Lambda0_mass(reader, "Lambda0_mass");
  TTreeReaderValue<float> mother_pv_dca_stddev(reader, "Lambda0_PV_DCA_StdDev");
  TTreeReaderValue<int> pdg1(reader, "track_1_PDG_ID");
  TTreeReaderValue<int> pdg2(reader, "track_2_PDG_ID");
  TTreeReaderValue<float> Lambda0_p(reader, "Lambda0_p");
  TTreeReaderValue<float> Lambda0_pT(reader, "Lambda0_pT");
  TTreeReaderValue<float> Lambda0_pseudorapidity(reader, "Lambda0_pseudorapidity");
  TTreeReaderValue<float> Lambda0_phi(reader, "Lambda0_phi");
  TTreeReaderValue<float> Lambda0_DIRA(reader, "Lambda0_DIRA");
  TTreeReaderValue<float> Lambda0_decayLength(reader, "Lambda0_decayLength");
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
  TTreeReaderValue<float> Lambda0_mass_ls(reader_ls, "Lambda0_mass");
  TTreeReaderValue<float> mother_pv_dca_stddev_ls(reader_ls, "Lambda0_PV_DCA_StdDev");
  TTreeReaderValue<int> pdg1_ls(reader_ls, "track_1_PDG_ID");
  TTreeReaderValue<int> pdg2_ls(reader_ls, "track_2_PDG_ID");
  TTreeReaderValue<float> Lambda0_p_ls(reader_ls, "Lambda0_p");
  TTreeReaderValue<float> Lambda0_pT_ls(reader_ls, "Lambda0_pT");
  TTreeReaderValue<float> Lambda0_pseudorapidity_ls(reader_ls, "Lambda0_pseudorapidity");
  TTreeReaderValue<float> Lambda0_phi_ls(reader_ls, "Lambda0_phi");
  TTreeReaderValue<float> Lambda0_DIRA_ls(reader_ls, "Lambda0_DIRA");
  TTreeReaderValue<float> Lambda0_decayLength_ls(reader_ls, "Lambda0_decayLength");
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

  using lambda_ks_jet::Species;
  using lambda_ks_jet::Combined;
  using lambda_ks_jet::Lambda;
  using lambda_ks_jet::LambdaBar;
  using lambda_ks_jet::identify_species;

  using Category = lambda_ks_jet::SiliconCategory;
  using lambda_ks_jet::classify_silicon;

  struct Histograms
  {
    TH1D one_dimensional[12];
    TH2D two_dimensional[7];
  };
  const auto make_histograms = [](const char *name, const char *label, const char *mass_axis, const char *suffix)
  {
    Histograms histograms = {
        {
            {Form("%s_mass_%s", name, suffix), Form("Lambda0_mass;%s (GeV);Candidates", mass_axis), 200, 1.08, 1.15},
            {Form("%s_p_%s", name, suffix), "Lambda0_p;p (GeV);Candidates", 200, 0, 10},
            {Form("%s_pT_%s", name, suffix), "Lambda0_pT;p_{T} (GeV);Candidates", 200, 0, 10},
            {Form("%s_pseudorapidity_%s", name, suffix), "Lambda0_pseudorapidity;#eta;Candidates", 200, -1.5, 1.5},
            {Form("%s_phi_%s", name, suffix), "Lambda0_phi;#phi (rad);Candidates", 200, -TMath::Pi(), TMath::Pi()},
            {Form("%s_decayLength_%s", name, suffix), "Lambda0_decayLength;Decay Length (cm);Candidates", 200, 0, 10},
            {Form("%s_DIRA_%s", name, suffix), "Lambda0_DIRA;DIRA;Candidates", 200, -1, 1},
            {Form("%s_pairDCA_%s", name, suffix), "Lambda0_pairDCA;pairDCA (cm);Candidates", 200, 0, 1},
            {Form("%s_pairDCAxy_%s", name, suffix), "Lambda0_pairDCAxy;pairDCAxy (cm);Candidates", 200, 0, 1},
            {Form("%s_track1PV_DCAxy_%s", name, suffix), "Lambda0_track1PV_DCAxy;track1PV_DCAxy (cm);Candidates", 200, 0, 2},
            {Form("%s_track2PV_DCAxy_%s", name, suffix), "Lambda0_track2PV_DCAxy;track2PV_DCAxy (cm);Candidates", 200, 0, 2},
            {Form("%s_PV_DCA_StdDev_%s", name, suffix), ";Mother PV DCA StdDev;Candidates", 200, 0, 1000}
        },
        {
            {Form("%s_mass_vs_pT_%s", name, suffix), Form("Lambda0_mass;%s p_{T} (GeV);%s (GeV);Candidates", label, mass_axis), 50, 0, 5, 50, 1.08, 1.15},
            {Form("%s_mass_vs_eta_%s", name, suffix), Form("Lambda0_mass;%s #eta;%s (GeV);Candidates", label, mass_axis), 50, -1.5, 1.5, 50, 1.08, 1.15},
            {Form("%s_mass_vs_phi_%s", name, suffix), Form("Lambda0_mass;%s #phi (rad);%s (GeV);Candidates", label, mass_axis), 50, -TMath::Pi(), TMath::Pi(), 50, 1.08, 1.15},
            {Form("%s_mass_vs_decayLength_%s", name, suffix), Form("Lambda0_mass;%s decay Length (cm);%s (GeV);Candidates", label, mass_axis), 50, 0, 10, 50, 1.08, 1.15},
            {Form("%s_mass_vs_pairDCA_%s", name, suffix), Form("Lambda0_mass;pair DCA (cm);%s (GeV);Candidates", mass_axis), 50, 0, 1, 50, 1.08, 1.15},
            {Form("%s_mass_vs_pairDCAxy_%s", name, suffix), Form("Lambda0_mass;2D pair DCA (cm);%s (GeV);Candidates", mass_axis), 50, 0, 1, 50, 1.08, 1.15},
            {Form("%s_mass_vs_PV_DCA_StdDev_%s", name, suffix), Form(";Mother PV DCA StdDev;%s (GeV);Candidates", mass_axis), 100, 0, 1000, 200, 1.08, 1.15}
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
  const auto make_category = [&make_histograms](const char *category, const char *name,
                                               const char *label, const char *mass_axis)
  {
    const TString like_sign_suffix = TString::Format("%s_ls", category);
    return CategoryHistograms{category, make_histograms(name, label, mass_axis, category),
        make_histograms(name, label, mass_axis, like_sign_suffix.Data())};
  };
  const auto make_pt_histograms = [](const char *name, const char *mass_axis, const char *category)
  {
    std::array<TH1D, 8> histograms;
    for (std::size_t bin = 0; bin < histograms.size(); ++bin)
    {
      auto &h = histograms[bin];
      h.SetName(Form("%s_mass_%s_bin%zu", name, category, bin));
      h.SetTitle(Form("Lambda0_mass;%s (GeV);Candidates", mass_axis));
      h.SetBins(200, 1.08, 1.15);
      h.SetDirectory(nullptr);
    }
    return histograms;
  };

  struct SpeciesHistograms
  {
    const char *name;
    const char *label;
    const char *subdirectory;
    const char *background_label;
    CategoryHistograms matched;
    std::array<TH1D, 8> opposite_sign_pt;
    std::array<TH1D, 8> like_sign_pt;
  };
  const auto make_species = [&](const char *name, const char *label, const char *subdirectory,
                                const char *mass_axis, const char *background_label)
  {
    return SpeciesHistograms{name, label, subdirectory, background_label,
        make_category("match", name, label, mass_axis), make_pt_histograms(name, mass_axis, "match"), make_pt_histograms(name, mass_axis, "match_ls")};
  };
  SpeciesHistograms species_histograms[] = {
      make_species("Lambda0", "#Lambda^{0} + #bar{#Lambda}^{0}", "", "M_{p#pi^{-}+c.c.}", "Like-sign Background"),
      make_species("Lambda", "#Lambda^{0}", "Lambda", "M_{p#pi^{-}}", "Like-sign (++) Background"),
      make_species("LambdaBar", "#bar{#Lambda}^{0}", "LambdaBar", "M_{#bar{p}#pi^{+}}", "Like-sign (--) Background")
  };

  Long64_t n_read = 0, n_bc0 = 0, n_selected = 0, n_unknown_species = 0;
  while (reader.Next())
  {
    ++n_read;
    if (*bc1 != 0 || *bc2 != 0) continue;
    ++n_bc0;
    if (!lambda_ks_jet::pass_pv(*pvz)) continue;
    if (!(std::abs(*Lambda0_pseudorapidity) < 1.1)) continue;

    const Category category = classify_silicon(*nmvtx1, *nmvtx2, *nintt1, *nintt2);
    const bool in_signal_window = *Lambda0_mass > 1.108 && *Lambda0_mass < 1.120;
    if (category == Category::Match && in_signal_window) ++n_selected;

    const Species species = identify_species(*pdg1, *pdg2);
    const auto fill = [&](SpeciesHistograms &sample)
    {
      if (category == Category::Match)
      {
        auto &histograms = sample.matched.opposite_sign;
        histograms.one_dimensional[0].Fill(*Lambda0_mass);
        histograms.two_dimensional[0].Fill(*Lambda0_pT, *Lambda0_mass);
        histograms.two_dimensional[1].Fill(*Lambda0_pseudorapidity, *Lambda0_mass);
        histograms.two_dimensional[2].Fill(*Lambda0_phi, *Lambda0_mass);
        histograms.two_dimensional[3].Fill(*Lambda0_decayLength, *Lambda0_mass);
        histograms.two_dimensional[4].Fill(*pairdca, *Lambda0_mass);
        histograms.two_dimensional[5].Fill(*pairdcaxy, *Lambda0_mass);
        if (std::isfinite(*mother_pv_dca_stddev)) histograms.two_dimensional[6].Fill(*mother_pv_dca_stddev, *Lambda0_mass);

        if (in_signal_window)
        {
          if (std::isfinite(*Lambda0_p)) histograms.one_dimensional[1].Fill(*Lambda0_p);
          if (std::isfinite(*Lambda0_pT)) histograms.one_dimensional[2].Fill(*Lambda0_pT);
          if (std::isfinite(*Lambda0_pseudorapidity)) histograms.one_dimensional[3].Fill(*Lambda0_pseudorapidity);
          if (std::isfinite(*Lambda0_phi)) histograms.one_dimensional[4].Fill(*Lambda0_phi);
          if (std::isfinite(*Lambda0_decayLength)) histograms.one_dimensional[5].Fill(*Lambda0_decayLength);
          if (std::isfinite(*Lambda0_DIRA)) histograms.one_dimensional[6].Fill(*Lambda0_DIRA);
          if (std::isfinite(*pairdca)) histograms.one_dimensional[7].Fill(*pairdca);
          if (std::isfinite(*pairdcaxy)) histograms.one_dimensional[8].Fill(*pairdcaxy);
          if (std::isfinite(*trackpv_dcaxy1)) histograms.one_dimensional[9].Fill(*trackpv_dcaxy1);
          if (std::isfinite(*trackpv_dcaxy2)) histograms.one_dimensional[10].Fill(*trackpv_dcaxy2);
          if (std::isfinite(*mother_pv_dca_stddev)) histograms.one_dimensional[11].Fill(*mother_pv_dca_stddev);
        }
        const int bin = lambda_ks_jet::v0_pt_bin(*Lambda0_pT);
        if (bin >= 0) sample.opposite_sign_pt[bin].Fill(*Lambda0_mass);
      }
    };
    fill(species_histograms[Combined]);
    if (species == Combined) ++n_unknown_species;
    else fill(species_histograms[species]);
  }
  if (n_read != tree.GetEntries())
  {
    Error("plot_lambda", "Read only %lld of %lld candidates", n_read, tree.GetEntries());
    return;
  }

  Long64_t n_read_ls = 0, n_bc0_ls = 0, n_selected_ls = 0, n_unknown_species_ls = 0;
  while (reader_ls.Next())
  {
    ++n_read_ls;
    if (*bc1_ls != 0 || *bc2_ls != 0) continue;
    ++n_bc0_ls;
    if (!lambda_ks_jet::pass_pv(*pvz_ls)) continue;
    if (!(std::abs(*Lambda0_pseudorapidity_ls) < 1.1)) continue;

    const Category category = classify_silicon(*nmvtx1_ls, *nmvtx2_ls, *nintt1_ls, *nintt2_ls);
    const bool in_signal_window = *Lambda0_mass_ls > 1.108 && *Lambda0_mass_ls < 1.120;
    if (category == Category::Match && in_signal_window) ++n_selected_ls;

    const Species species = identify_species(*pdg1_ls, *pdg2_ls);
    const auto fill = [&](SpeciesHistograms &sample)
    {
      if (category == Category::Match)
      {
        auto &histograms = sample.matched.like_sign;
        histograms.one_dimensional[0].Fill(*Lambda0_mass_ls);
        histograms.two_dimensional[0].Fill(*Lambda0_pT_ls, *Lambda0_mass_ls);
        histograms.two_dimensional[1].Fill(*Lambda0_pseudorapidity_ls, *Lambda0_mass_ls);
        histograms.two_dimensional[2].Fill(*Lambda0_phi_ls, *Lambda0_mass_ls);
        histograms.two_dimensional[3].Fill(*Lambda0_decayLength_ls, *Lambda0_mass_ls);
        histograms.two_dimensional[4].Fill(*pairdca_ls, *Lambda0_mass_ls);
        histograms.two_dimensional[5].Fill(*pairdcaxy_ls, *Lambda0_mass_ls);
        if (std::isfinite(*mother_pv_dca_stddev_ls)) histograms.two_dimensional[6].Fill(*mother_pv_dca_stddev_ls, *Lambda0_mass_ls);

        if (in_signal_window)
        {
          if (std::isfinite(*Lambda0_p_ls)) histograms.one_dimensional[1].Fill(*Lambda0_p_ls);
          if (std::isfinite(*Lambda0_pT_ls)) histograms.one_dimensional[2].Fill(*Lambda0_pT_ls);
          if (std::isfinite(*Lambda0_pseudorapidity_ls)) histograms.one_dimensional[3].Fill(*Lambda0_pseudorapidity_ls);
          if (std::isfinite(*Lambda0_phi_ls)) histograms.one_dimensional[4].Fill(*Lambda0_phi_ls);
          if (std::isfinite(*Lambda0_decayLength_ls)) histograms.one_dimensional[5].Fill(*Lambda0_decayLength_ls);
          if (std::isfinite(*Lambda0_DIRA_ls)) histograms.one_dimensional[6].Fill(*Lambda0_DIRA_ls);
          if (std::isfinite(*pairdca_ls)) histograms.one_dimensional[7].Fill(*pairdca_ls);
          if (std::isfinite(*pairdcaxy_ls)) histograms.one_dimensional[8].Fill(*pairdcaxy_ls);
          if (std::isfinite(*trackpv_dcaxy1_ls)) histograms.one_dimensional[9].Fill(*trackpv_dcaxy1_ls);
          if (std::isfinite(*trackpv_dcaxy2_ls)) histograms.one_dimensional[10].Fill(*trackpv_dcaxy2_ls);
          if (std::isfinite(*mother_pv_dca_stddev_ls)) histograms.one_dimensional[11].Fill(*mother_pv_dca_stddev_ls);
        }
        const int bin = lambda_ks_jet::v0_pt_bin(*Lambda0_pT_ls);
        if (bin >= 0) sample.like_sign_pt[bin].Fill(*Lambda0_mass_ls);
      }
    };
    fill(species_histograms[Combined]);
    if (species == Combined) ++n_unknown_species_ls;
    else fill(species_histograms[species]);
  }
  if (n_read_ls != tree_ls.GetEntries())
  {
    Error("plot_lambda", "Read only %lld of %lld candidates", n_read_ls, tree_ls.GetEntries());
    return;
  }

  gStyle->SetOptStat(0);
  gStyle->SetOptTitle(0);
  gSystem->mkdir(output_dir, true);
  TFile output(Form("%s/lambda_histograms.root", output_dir), "RECREATE");
  if (output.IsZombie()) return;
  TNamed("pv_selection", lambda_ks_jet::kPVSelection).Write();
  TNamed("v0_selection", "both BC0 and abs(eta_V0)<1.1; abs(primary_vertex_z)<10").Write();
  TNamed("input_directory", data_dir.Data()).Write();
  TNamed("input_runs", lambda_ks_jet::format_runs(runs).Data()).Write();


  std::cout << "Candidates read: " << n_read << ", BC0: " << n_bc0
            << ", BC0 + PV z + eta + mass window: " << n_selected << '\n';

  TNamed("species_selection", "Lambda and LambdaBar split by the unique daughter PDG ID +2212 and -2212; "
      "undetermined candidates remain in the combined histograms").Write();
  if (n_unknown_species || n_unknown_species_ls)
    Warning("plot_lambda", "Kept %lld opposite-sign and %lld like-sign candidates with ambiguous proton PDG in the combined sample",
            n_unknown_species, n_unknown_species_ls);

  for (auto &sample : species_histograms) {
    for (auto *set : {&sample.matched.opposite_sign,&sample.matched.like_sign}) {
        for (auto &h : set->one_dimensional) h.Write();
        for (auto &h : set->two_dimensional) h.Write();
      }
    for (auto &h : sample.opposite_sign_pt) h.Write();
    for (auto &h : sample.like_sign_pt) h.Write();
  }
  output.Flush();
  draw_lambda_qa(output,figure_dir,lambda_ks_jet::is_run3oo(data_dir));
}
