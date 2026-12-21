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

void plot_lambda(const char *input_dir = lambda_ks_jet::default_dataset, const char *run_list = nullptr)
{
  const TString data_dir = lambda_ks_jet::input_directory(input_dir);
  const TString legend_header = TString::Format("#it{#bf{sPHENIX}} Internal, %s",
      lambda_ks_jet::is_run3oo(data_dir) ? "run3oo" : "run3pp");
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
  using lambda_ks_jet::silicon_index;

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
    CategoryHistograms categories[4];
    std::array<TH1D, 8> opposite_sign_pt;
    std::array<TH1D, 8> like_sign_pt;
  };
  const auto make_species = [&](const char *name, const char *label, const char *subdirectory,
                                const char *mass_axis, const char *background_label)
  {
    return SpeciesHistograms{name, label, subdirectory, background_label, {
        make_category("inclusive", name, label, mass_axis),
        make_category("match", name, label, mass_axis),
        make_category("unmatch", name, label, mass_axis),
        make_category("mix", name, label, mass_axis)
    }, make_pt_histograms(name, mass_axis, "match"), make_pt_histograms(name, mass_axis, "match_ls")};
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
    if (in_signal_window) ++n_selected;

    const Species species = identify_species(*pdg1, *pdg2);
    const auto fill = [&](SpeciesHistograms &sample)
    {
      for (Category selection : {Category::Inclusive, category})
      {
        auto &histograms = sample.categories[silicon_index(selection)].opposite_sign;
        histograms.one_dimensional[0].Fill(*Lambda0_mass);
        histograms.two_dimensional[0].Fill(*Lambda0_pT, *Lambda0_mass);
        histograms.two_dimensional[1].Fill(*Lambda0_pseudorapidity, *Lambda0_mass);
        histograms.two_dimensional[2].Fill(*Lambda0_phi, *Lambda0_mass);
        histograms.two_dimensional[3].Fill(*Lambda0_decayLength, *Lambda0_mass);
        histograms.two_dimensional[4].Fill(*pairdca, *Lambda0_mass);
        histograms.two_dimensional[5].Fill(*pairdcaxy, *Lambda0_mass);
        if (std::isfinite(*mother_pv_dca_stddev)) histograms.two_dimensional[6].Fill(*mother_pv_dca_stddev, *Lambda0_mass);

        if (!in_signal_window) continue;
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

      if (category == Category::Match)
      {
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
    if (in_signal_window) ++n_selected_ls;

    const Species species = identify_species(*pdg1_ls, *pdg2_ls);
    const auto fill = [&](SpeciesHistograms &sample)
    {
      for (Category selection : {Category::Inclusive, category})
      {
        auto &histograms = sample.categories[silicon_index(selection)].like_sign;
        histograms.one_dimensional[0].Fill(*Lambda0_mass_ls);
        histograms.two_dimensional[0].Fill(*Lambda0_pT_ls, *Lambda0_mass_ls);
        histograms.two_dimensional[1].Fill(*Lambda0_pseudorapidity_ls, *Lambda0_mass_ls);
        histograms.two_dimensional[2].Fill(*Lambda0_phi_ls, *Lambda0_mass_ls);
        histograms.two_dimensional[3].Fill(*Lambda0_decayLength_ls, *Lambda0_mass_ls);
        histograms.two_dimensional[4].Fill(*pairdca_ls, *Lambda0_mass_ls);
        histograms.two_dimensional[5].Fill(*pairdcaxy_ls, *Lambda0_mass_ls);
        if (std::isfinite(*mother_pv_dca_stddev_ls)) histograms.two_dimensional[6].Fill(*mother_pv_dca_stddev_ls, *Lambda0_mass_ls);

        if (!in_signal_window) continue;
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

      if (category == Category::Match)
      {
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

  const bool log_y[12] = {false, true, true, false, false, false, false, false, false, false, false, true};

  std::cout << "Candidates read: " << n_read << ", BC0: " << n_bc0
            << ", BC0 + PV z + eta + mass window: " << n_selected << '\n';

  TNamed("species_selection", "Lambda and LambdaBar split by the unique daughter PDG ID +2212 and -2212; "
      "undetermined candidates remain in the combined histograms").Write();
  if (n_unknown_species || n_unknown_species_ls)
    Warning("plot_lambda", "Kept %lld opposite-sign and %lld like-sign candidates with ambiguous proton PDG in the combined sample",
            n_unknown_species, n_unknown_species_ls);

  for (auto &sample : species_histograms)
  {
    const TString sample_dir = *sample.subdirectory ? TString::Format("%s/%s", output_dir, sample.subdirectory)
                                                     : TString(output_dir);
    gSystem->mkdir(sample_dir.Data(), true);

    for (auto &category : sample.categories)
    {
      TCanvas canvas(Form("c_lambda_%s_%s", sample.name, category.name), sample.label, 700, 900);
      TCanvas overview(Form("c_lambda_overview_%s_%s", sample.name, category.name), sample.label, 800*3, 800*4);
      overview.Divide(3, 4);
      TCanvas canvas2D(Form("c2D_lambda_%s_%s", sample.name, category.name), sample.label, 700*2, 900);
      canvas2D.Divide(2, 1);
      TCanvas overview2D(Form("c2D_lambda_overview_%s_%s", sample.name, category.name), sample.label, 800*2, 800*7);
      overview2D.Divide(2, 7);

      for (int i = 0; i < 12; ++i)
      {
        TH1D &h = category.opposite_sign.one_dimensional[i];
        h.SetLineColor(kBlue + 1);
        h.SetLineWidth(2);
        h.GetXaxis()->SetTitleSize(0.045);
        h.GetYaxis()->SetTitleSize(0.045);
        if (log_y[i] && h.GetMaximum() > 0) h.SetMinimum(0.5);
        else h.SetMinimum(0.0);

        TH1D &h_ls = category.like_sign.one_dimensional[i];
        h_ls.SetLineColor(kRed + 1);
        h_ls.SetLineWidth(2);
        h_ls.GetXaxis()->SetTitleSize(0.045);
        h_ls.GetYaxis()->SetTitleSize(0.045);
        if (log_y[i] && h_ls.GetMaximum() > 0) h_ls.SetMinimum(0.5);
        else h_ls.SetMinimum(0.0);

        canvas.cd();
        canvas.SetLeftMargin(0.14);
        canvas.SetBottomMargin(0.14);
        canvas.SetTopMargin(0.3);
        canvas.SetLogy(log_y[i] && h.GetMaximum() > 0);
        h.Draw("hist");
        h_ls.Draw("hist same");

        TLegend legend(0.1, 0.75, 0.5, 0.9);
        legend.SetBorderSize(0);
        legend.SetFillStyle(0);
        legend.SetTextSize(0.03);
        legend.SetTextFont(42);
        legend.SetHeader(legend_header);
        legend.AddEntry(&h, sample.label, "l");
        legend.AddEntry(&h_ls, sample.background_label, "l");
        legend.Draw();

        canvas.SaveAs(Form("%s/%s.png", sample_dir.Data(), h.GetName()));

        overview.cd(i + 1);
        gPad->SetLeftMargin(0.14);
        gPad->SetBottomMargin(0.14);
        gPad->SetLogy(log_y[i] && h.GetMaximum() > 0);
        h.Draw("hist");
        h_ls.Draw("hist same");

        output.cd();
        h.Write();
        h_ls.Write();
        std::cout << h.GetName() << ": entries=" << h.GetEntries()
                  << ", underflow=" << h.GetBinContent(0)
                  << ", overflow=" << h.GetBinContent(h.GetNbinsX() + 1) << '\n';
        std::cout << h_ls.GetName() << ": entries=" << h_ls.GetEntries()
                  << ", underflow=" << h_ls.GetBinContent(0)
                  << ", overflow=" << h_ls.GetBinContent(h_ls.GetNbinsX() + 1) << '\n';

      }
      overview.SaveAs(Form("%s/lambda_distributions_%s.png", sample_dir.Data(), category.name));

      for (int i = 0; i < 7; ++i)
      {
        TH2D &h = category.opposite_sign.two_dimensional[i];
        h.GetXaxis()->SetTitleSize(0.045);
        h.GetYaxis()->SetTitleSize(0.045);

        TH2D &h_ls = category.like_sign.two_dimensional[i];
        h_ls.GetXaxis()->SetTitleSize(0.045);
        h_ls.GetYaxis()->SetTitleSize(0.045);

        canvas2D.cd(1);
        gPad->SetLeftMargin(0.14);
        gPad->SetBottomMargin(0.14);
        gPad->SetTopMargin(0.3);
        h.Draw("colz");

        TLegend legend_1(0.1, 0.75, 0.5, 0.9);
        legend_1.SetBorderSize(0);
        legend_1.SetFillStyle(0);
        legend_1.SetTextSize(0.03);
        legend_1.SetTextFont(42);
        legend_1.SetHeader(legend_header);
        legend_1.AddEntry(&h, sample.label, "F");
        legend_1.Draw();

        canvas2D.cd(2);
        gPad->SetLeftMargin(0.14);
        gPad->SetBottomMargin(0.14);
        gPad->SetTopMargin(0.3);
        h_ls.Draw("colz");

        TLegend legend_2(0.1, 0.75, 0.5, 0.9);
        legend_2.SetBorderSize(0);
        legend_2.SetFillStyle(0);
        legend_2.SetTextSize(0.03);
        legend_2.SetTextFont(42);
        legend_2.SetHeader(legend_header);
        legend_2.AddEntry(&h_ls, sample.background_label, "F");
        legend_2.Draw();

        canvas2D.SaveAs(Form("%s/%s.png", sample_dir.Data(), h.GetName()));

        overview2D.cd(2*i + 1);
        gPad->SetLeftMargin(0.14);
        gPad->SetBottomMargin(0.14);
        h.Draw("colz");

        overview2D.cd(2*i + 2);
        gPad->SetLeftMargin(0.14);
        gPad->SetBottomMargin(0.14);
        h_ls.Draw("colz");

        output.cd();
        h.Write();
        h_ls.Write();
      }
      overview2D.SaveAs(Form("%s/lambda_2Ddistributions_%s.png", sample_dir.Data(), category.name));
    }

    TCanvas canvas_match_ptbins(Form("c_lambda_match_ptbins_%s", sample.name), sample.label, 800*3, 800*3);
    canvas_match_ptbins.Divide(3, 3);

    std::array<TH1D, 8> os_minus_ls;
    TCanvas canvas_difference(Form("c_lambda_os_minus_ls_%s", sample.name), "Opposite-sign minus like-sign", 800*3, 800*3);
    canvas_difference.Divide(3, 3);

    const auto draw_pt_range = [&](int i)
    {
      TLatex pt_label;
      pt_label.SetNDC();
      pt_label.SetTextAlign(22);
      pt_label.SetTextFont(42);
      pt_label.SetTextSize(0.046);
      const double label_x = (gPad->GetLeftMargin() + 1 - gPad->GetRightMargin()) / 2;
      const double label_y = 1 - gPad->GetTopMargin() / 2;
      pt_label.DrawLatex(label_x, label_y, Form("%.1f < p_{T} < %.1f GeV/c", lambda_ks_jet::v0_pt_edges[i], lambda_ks_jet::v0_pt_edges[i + 1]));
    };

    for (int i = 0; i < 8; ++i)
    {
      TH1D &h = sample.opposite_sign_pt[i];
      h.SetLineColor(kBlue + 1);
      h.SetLineWidth(2);
      h.GetXaxis()->SetTitleSize(0.045);
      h.GetYaxis()->SetTitleSize(0.045);
      if (h.GetMaximum() > 0) h.SetMinimum(0.5);
      else h.SetMinimum(0.0);

      TH1D &h_ls = sample.like_sign_pt[i];
      h_ls.SetLineColor(kRed + 1);
      h_ls.SetLineWidth(2);
      h_ls.GetXaxis()->SetTitleSize(0.045);
      h_ls.GetYaxis()->SetTitleSize(0.045);
      if (h_ls.GetMaximum() > 0) h_ls.SetMinimum(0.5);
      else h_ls.SetMinimum(0.0);

      canvas_match_ptbins.cd(i + 1);
      canvas_match_ptbins.SetLeftMargin(0.14);
      canvas_match_ptbins.SetBottomMargin(0.14);
      gPad->SetTopMargin(0.12);
      gPad->SetLogy(false);
      h.Draw("hist");
      h_ls.Draw("hist same");

      TLegend legend(0.1, 0.75, 0.5, 0.9);
      legend.SetBorderSize(0);
      legend.SetFillStyle(0);
      legend.SetTextSize(0.03);
      legend.SetTextFont(42);
      legend.SetHeader(legend_header);
      legend.AddEntry(&h, sample.label, "l");
      legend.AddEntry(&h_ls, sample.background_label, "l");
      legend.DrawClone();

      draw_pt_range(i);

      auto &difference = os_minus_ls[i];
      difference = h;
      difference.SetDirectory(nullptr);
      difference.SetName(Form("%s_os_minus_ls", h.GetName()));
      if (difference.GetSumw2N() == 0) difference.Sumw2();
      difference.Add(&h_ls, -1.0);
      difference.SetMinimum();
      difference.SetMaximum();
      difference.GetYaxis()->SetTitle("OS - LS candidates");
      const double low = std::min(0.0, difference.GetMinimum());
      const double high = std::max(0.0, difference.GetMaximum());
      const double padding = 0.08 * std::max(1.0, high - low);
      difference.SetMinimum(low - padding);
      difference.SetMaximum(high + padding);

      canvas_difference.cd(i + 1);
      gPad->SetTopMargin(0.12);
      gPad->SetLogy(false);
      difference.Draw("hist");
      TLine zero(difference.GetXaxis()->GetXmin(), 0, difference.GetXaxis()->GetXmax(), 0);
      zero.SetLineColor(kGray + 2);
      zero.SetLineStyle(2);
      zero.DrawClone();
      draw_pt_range(i);

      output.cd();
      h.Write();
      h_ls.Write();
    }
    canvas_match_ptbins.SaveAs(Form("%s/lambda_mass_distributions_ptbins.png", sample_dir.Data()));
    canvas_difference.SaveAs(Form("%s/lambda_mass_distributions_ptbins_os_minus_ls.png", sample_dir.Data()));
  }

  for (const Category category : {Category::Inclusive, Category::Match, Category::Unmatch, Category::Mix})
  {
    auto &combined_category = species_histograms[Combined].categories[silicon_index(category)];
    TH1D combined(combined_category.opposite_sign.one_dimensional[0]);
    TH1D lambda(species_histograms[Lambda].categories[silicon_index(category)].opposite_sign.one_dimensional[0]);
    TH1D lambda_bar(species_histograms[LambdaBar].categories[silicon_index(category)].opposite_sign.one_dimensional[0]);
    combined.SetDirectory(nullptr);
    lambda.SetDirectory(nullptr);
    lambda_bar.SetDirectory(nullptr);
    TCanvas comparison(Form("c_lambda_species_%s", combined_category.name), "Lambda and Lambdabar mass", 900, 700);
    comparison.SetTopMargin(0.2);
    combined.SetLineColor(kBlack);
    lambda.SetLineColor(kBlue + 1);
    lambda_bar.SetLineColor(kRed + 1);
    const double ymax = std::max({combined.GetMaximum(), lambda.GetMaximum(), lambda_bar.GetMaximum()});
    combined.SetMaximum(ymax > 0 ? 1.15 * ymax : 1.0);
    combined.Draw("hist");
    lambda.Draw("hist same");
    lambda_bar.Draw("hist same");
    TLegend legend(0.15, 0.81, 0.85, 0.93);
    legend.SetBorderSize(0);
    legend.SetFillStyle(0);
    legend.SetNColumns(3);
    legend.AddEntry(&combined, species_histograms[Combined].label, "l");
    legend.AddEntry(&lambda, species_histograms[Lambda].label, "l");
    legend.AddEntry(&lambda_bar, species_histograms[LambdaBar].label, "l");
    legend.Draw();
    comparison.SaveAs(Form("%s/lambda_mass_species_%s.png", output_dir, combined_category.name));
  }

  std::cout << "Saved plots and lambda_histograms.root in " << output_dir << std::endl;
}
