#ifndef LAMBDA_KS_JET_MASS_SPECTRA_H
#define LAMBDA_KS_JET_MASS_SPECTRA_H

#include "jet_event_matching.h"
#include "v0_candidate_categories.h"
#include "merged_run_inputs.h"

#include <TDirectory.h>
#include <TFile.h>
#include <TH1D.h>
#include <TMath.h>
#include <TNamed.h>
#include <TParameter.h>
#include <TTreeReader.h>
#include <TTreeReaderArray.h>
#include <TTreeReaderValue.h>

#include <algorithm>
#include <array>
#include <memory>
#include <optional>

namespace lambda_ks_jet
{
enum class JetRegion { InJet, OutOfJet, Unselected };
inline constexpr std::array<const char *, 2> jet_region_names = {"in_jet", "out_of_jet"};
inline constexpr char ue_subtracted_region[] = "in_jet_UEsub";
inline constexpr char pc_control_region[] = "perpendicular_cones";
inline constexpr double pc_cone_radius = 0.4;
inline constexpr double v0_eta_acceptance = 1.1;
inline constexpr double jet_eta_acceptance = 0.7;
// Reference-axis containment gives untruncated R=0.4 cones for MC and data.
// This is an area diagnostic, never a multiplicative correction for the jet signal.
inline double visible_cone_fraction(double eta, double radius)
{
  const double d = v0_eta_acceptance - std::abs(eta);
  if (d >= radius) return 1.;
  if (d <= -radius) return 0.;
  const double t = d/radius;
  return 1.-(std::acos(t)-t*std::sqrt(1.-t*t))/TMath::Pi();
}

struct MassCandidate
{
  float mass, pt;
  Species species;
  SiliconCategory silicon;
};

struct MassPair
{
  MassCandidate candidate;
  JetRegion region;
  float jet_pt;
  bool like_sign;
};

inline double perpendicular_cone_distance(const JetPair &pair)
{
  const double plus = TVector2::Phi_mpi_pi(pair.dphi - TMath::PiOver2());
  const double minus = TVector2::Phi_mpi_pi(pair.dphi + TMath::PiOver2());
  return std::hypot(pair.deta, std::min(std::abs(plus), std::abs(minus)));
}

inline std::optional<Jet> pc_reference_jet(const std::vector<Jet> &jets,
                                           double jet_radius, double cone_max,
                                           std::size_t *leading_index = nullptr)
{
  // Input already has finite E > 0, calibrated pT > 5 and finite directions.
  if (!(cone_max > 0)) return std::nullopt;
  // Select the leading eligible jet before testing containment. Never replace
  // an out-of-fiducial leading jet with another jet from the same event.
  const auto leading = std::max_element(jets.begin(), jets.end(),
      [](const Jet &a, const Jet &b) { return a.pt < b.pt; });
  if (leading == jets.end() || std::abs(leading->eta) + std::max(cone_max, pc_cone_radius) > v0_eta_acceptance)
    return std::nullopt;
  for (auto it = jets.begin(); it != jets.end(); ++it)
  {
    if (it == leading) continue;
    const auto separation = jet_pair(it->eta, it->phi, *leading);
    if (perpendicular_cone_distance(separation) < pc_cone_radius + jet_radius)
      return std::nullopt;
  }
  if (leading_index) *leading_index = static_cast<std::size_t>(leading - jets.begin());
  return *leading;
}

inline JetRegion jet_region(const JetPair &pair, double cone_max)
{
  if (pair.dr < cone_max) return JetRegion::InJet;
  if (perpendicular_cone_distance(pair) < pc_cone_radius) return JetRegion::OutOfJet;
  return JetRegion::Unselected;
}

template <typename Visitor>
bool visit_matched_candidates(const char *caller, const TString &pattern, const std::vector<int> &runs,
                              bool is_ks, int radius_code, double cone_max, Visitor visit)
{
  const TString particle = is_ks ? "K_S0" : "Lambda0";
  const TString jet_prefix = TString::Format("jet_unsubjet%02d_", radius_code);
  for (const bool like_sign : {false, true})
  {
    const int channel = (is_ks ? 0 : 2) + like_sign;
    TChain tree(matched_tree_names[channel]);
    tree.SetCacheSize(8 * 1024 * 1024);
    if (!add_matched_runs(tree, caller, pattern, runs)) return false;
    TTreeReader reader(&tree);
    TTreeReaderValue<int> run(reader, "runNumber"), event(reader, "eventNumber");
    TTreeReaderValue<int> bc1(reader, "track_1_bunch_crossing"), bc2(reader, "track_2_bunch_crossing");
    TTreeReaderValue<unsigned int> mvtx1(reader, "track_1_MVTX_nHits"), mvtx2(reader, "track_2_MVTX_nHits");
    TTreeReaderValue<unsigned int> intt1(reader, "track_1_INTT_nHits"), intt2(reader, "track_2_INTT_nHits");
    TTreeReaderValue<float> pvz(reader, "primary_vertex_z");
    TTreeReaderValue<float> mass(reader, particle + "_mass"), pt(reader, particle + "_pT");
    TTreeReaderValue<float> eta(reader, particle + "_pseudorapidity"), phi(reader, particle + "_phi");
    TTreeReaderArray<float> energy(reader, jet_prefix + "e"), jet_pt(reader, jet_prefix + "pt_calib");
    TTreeReaderArray<float> jet_eta(reader, jet_prefix + "eta"), jet_phi(reader, jet_prefix + "phi");
    std::unique_ptr<TTreeReaderValue<int>> pdg1, pdg2;
    if (!is_ks)
    {
      pdg1 = std::make_unique<TTreeReaderValue<int>>(reader, "track_1_PDG_ID");
      pdg2 = std::make_unique<TTreeReaderValue<int>>(reader, "track_2_PDG_ID");
    }
    Long64_t entries = 0;
    std::optional<std::uint64_t> previous_event;
    std::optional<Jet> reference;
    std::vector<Jet> eligible;
    while (reader.Next())
    {
      ++entries;
      if (!pass_pv(*pvz) || *bc1 != 0 || *bc2 != 0 || !std::isfinite(*mass) ||
          !(std::abs(*eta) < v0_eta_acceptance) || !std::isfinite(*phi)) continue;
      const auto key = event_key(*run, *event);
      if (previous_event != key)
      {
        const auto jets = jet_pt.GetSize();
        if (energy.GetSize() != jets || jet_eta.GetSize() != jets || jet_phi.GetSize() != jets)
        {
          Error(caller, "Mismatched jet vectors in run %d event %d", *run, *event);
          return false;
        }
        eligible.clear();
        for (std::size_t i = 0; i < jets; ++i)
        {
          const Jet jet{jet_pt[i], jet_eta[i], jet_phi[i]};
          if (eligible_jet(energy[i], jet)) eligible.push_back(jet);
        }
        reference = pc_reference_jet(eligible, radius_code / 10.0, cone_max);
        previous_event = key;
      }
      if (!reference) continue;
      const auto region = jet_region(jet_pair(*eta, *phi, *reference), cone_max);
      if (region == JetRegion::Unselected) continue;
      const Species species = is_ks ? Combined : identify_species(**pdg1, **pdg2);
      const auto silicon = classify_silicon(*mvtx1, *mvtx2, *intt1, *intt2);
      visit(MassPair{{*mass, *pt, species, silicon}, region, reference->pt, like_sign});
    }
    if (entries != tree.GetEntries())
    {
      Error(caller, "Incomplete read of matched tree %s", tree.GetName());
      return false;
    }
  }
  return true;
}

inline bool valid_cone_max(const char *caller, double cone_max)
{
  if (std::isfinite(cone_max) && cone_max > 0 && cone_max <= 1.0) return true;
  Error(caller, "Choose 0 < cone_max <= 1.0 for the in-jet cone");
  return false;
}

inline void write_jet_mass_metadata(const TString &pattern, const std::vector<int> &runs,
                                    int radius_code, double cone_max)
{
  TNamed("matching_input", pattern.Data()).Write();
  TNamed("input_runs", format_runs(runs).Data()).Write();
  TNamed("jet_radius", TString::Format("%.1f", radius_code / 10.0).Data()).Write();
  TNamed("pv_selection", kPVSelection).Write();
  TNamed("v0_selection", "BC0; abs(eta_V0)<1.1; finite mass and angles; broad spectra retain sidebands; inclusive=match+unmatch+mix; abs(primary_vertex_z)<10").Write();
  TNamed("jet_selection", jet_selection).Write();
  TNamed("region_selection", Form("in_jet: dR to leading eligible jet < %.8g; out_of_jet: union of PC+ and PC- "
      "(same jet eta, phi +/- pi/2, PC radius %.8g); common exposure: abs(eta_jet)<=%.8g and abs(eta_V0)<%.8g "
      "and neither PC overlaps another eligible jet (overlap distance < R_PC+R_jet); abs(primary_vertex_z)<10",
      cone_max, pc_cone_radius, v0_eta_acceptance-std::max(cone_max,pc_cone_radius), v0_eta_acceptance)).Write();
  TNamed("control_region", pc_control_region).Write();
  TParameter<double>("pc_radius", pc_cone_radius).Write();
  TParameter<double>("ue_area_scale", cone_max * cone_max / (2 * pc_cone_radius * pc_cone_radius)).Write();
}

// Fit windows for matched data and MC. QA plots can keep a wider Lambda range.
inline constexpr double ks_fit_mass_min = 0.4, ks_fit_mass_max = 0.6;
inline constexpr double lambda_fit_mass_min = 1.09, lambda_fit_mass_max = 1.14;
inline constexpr int mass_bins = 200;
inline constexpr int jet_pt_bin(float pt) { return pt <= 10 ? 0 : 1; }

inline void configure_mass_histogram(TH1D &hist, const char *name, bool is_ks,
                                     double lambda_mass_min = 1.08, double lambda_mass_max = 1.15)
{
  hist.SetName(name);
  hist.SetTitle(is_ks ? ";M_{#pi^{+}#pi^{-}} (GeV);Candidates" : ";M_{p#pi^{-}+c.c.} (GeV);Candidates");
  hist.SetBins(mass_bins, is_ks ? ks_fit_mass_min : lambda_mass_min, is_ks ? ks_fit_mass_max : lambda_mass_max);
  hist.SetDirectory(nullptr);
}

inline constexpr const auto &cone_candidate_pt_edges = v0_pt_edges;
inline constexpr std::array<const char *, 3> cone_jet_bins = {"pt5_10", "pt10_inf", "pt5_inf"};

inline int cone_candidate_pt_bin(float pt)
{
  return v0_pt_bin(pt) + 1;
}

inline TString cone_mass_key(const char *channel, int jet_bin, int candidate_bin)
{
  const TString bin = candidate_bin == 0 ? TString("all_v0_pt") : TString::Format("v0pt%d", candidate_bin - 1);
  return TString::Format("%s_%s_%s", channel, cone_jet_bins[jet_bin], bin.Data());
}

struct ConeMassHistograms
{
  std::array<std::array<TH1D, 9>, 3> histograms;

  void book(const char *channel, bool is_ks)
  {
    for (int j = 0; j < 3; ++j)
      for (int b = 0; b < 9; ++b)
        configure_mass_histogram(histograms[j][b], cone_mass_key(channel, j, b).Data(), is_ks);
  }

  void fill(float mass, float v0_pt, float jet_pt)
  {
    const int candidate_bin = cone_candidate_pt_bin(v0_pt);
    for (int jet_bin : {jet_pt_bin(jet_pt), 2})
    {
      histograms[jet_bin][0].Fill(mass);
      if (candidate_bin) histograms[jet_bin][candidate_bin].Fill(mass);
    }
  }

  void write() const
  {
    for (const auto &jet_bin : histograms)
      for (const auto &histogram : jet_bin) histogram.Write();
  }
};
}

#endif
