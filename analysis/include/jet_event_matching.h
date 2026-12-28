#ifndef LAMBDA_KS_JET_EVENT_MATCHING_H
#define LAMBDA_KS_JET_EVENT_MATCHING_H

#include "merged_run_inputs.h"

#include <TChain.h>
#include <TError.h>
#include <TFile.h>
#include <TParameter.h>
#include <TString.h>
#include <TVector2.h>

#include <array>
#include <cmath>
#include <cstdint>
#include <limits>
#include <vector>

namespace lambda_ks_jet
{
struct Jet
{
  float pt, eta, phi;
};

inline bool eligible_jet(float energy, const Jet &jet)
{
  return std::isfinite(energy) && energy > 0 && std::isfinite(jet.pt) && jet.pt > 5 &&
         std::isfinite(jet.eta) && std::isfinite(jet.phi);
}

inline std::uint64_t event_key(int run, int event)
{
  return (static_cast<std::uint64_t>(static_cast<std::uint32_t>(run)) << 32)
         | static_cast<std::uint32_t>(event);
}

inline int jet_radius_code(const char *caller, double radius)
{
  if (std::isfinite(radius) && radius >= 0.2 - 1e-6 && radius <= 0.8 + 1e-6)
  {
    const int code = static_cast<int>(std::lround(10 * radius));
    if (std::abs(code / 10.0 - radius) <= 1e-6) return code;
  }
  Error(caller, "Choose a reconstructed jet radius from 0.2 to 0.8 in steps of 0.1");
  return 0;
}

struct JetPair
{
  double deta = 0, dphi = 0, dr = std::numeric_limits<double>::infinity();
};

inline JetPair jet_pair(double eta, double phi, const Jet &jet)
{
  const double deta = eta - jet.eta;
  const double dphi = TVector2::Phi_mpi_pi(phi - jet.phi);
  return {deta, dphi, std::hypot(deta, dphi)};
}

inline constexpr int matched_schema_version = 2;
inline constexpr int first_readable_matched_schema_version = 1;
inline constexpr std::array<const char *, 4> matched_tree_names = {"ks_os", "ks_ls", "lambda_os", "lambda_ls"};
inline constexpr std::array<const char *, 4> candidate_channels = {"pipi", "pipi_likesign", "ppi", "ppi_likesign"};
inline constexpr const char *jet_selection =
    "same run/event; scaled GL1 OR {12,15,20,21,22,23,32,33,34}; V0 with finite eta/phi and at least "
    "one eligible jet among R02-R08; jet eligibility: finite E>0, calibrated pT>5 GeV and finite eta/phi";

inline TString match_branch(const char *stem, int radius_code)
{
  return TString::Format("%s_R%02d", stem, radius_code);
}

inline TString matched_file_pattern(const TString &input_dir, const char *matching_dir = nullptr)
{
  TString folder;
  if (matching_dir && *matching_dir) folder = matching_dir;
  else
  {
    const char *system = is_run3oo(input_dir) ? "run3oo" : "run3pp";
    const auto leaf = TString(gSystem->BaseName(input_dir.Data()));
    folder = TString(data_base) + "/" + system + "/match/";
    if (input_dir.Contains("/merge/")) folder += leaf;
    else folder += figure_tag() + "/" + leaf;
  }
  return TString::Format("%s/v0_jet_matched_%%d.root", folder.Data());
}

inline bool add_matched_runs(TChain &tree, const char *caller, const TString &pattern, const std::vector<int> &runs)
{
  for (int run : runs)
  {
    const auto path = file_for_run(pattern, run);
    TFile file(path.Data(), "READ");
    auto *schema = file.Get<TParameter<int>>("matching_schema");
    auto *stored_run = file.Get<TParameter<int>>("run");
    if (file.IsZombie() || file.TestBit(TFile::kRecovered) || !schema ||
        schema->GetVal() < first_readable_matched_schema_version || schema->GetVal() > matched_schema_version ||
        !stored_run || stored_run->GetVal() != run ||
        !file.Get<TTree>(tree.GetName()))
    {
      Error(caller, "Rebuild invalid matched tree %s for run %d in %s", tree.GetName(), run, path.Data());
      return false;
    }
    if (!tree.Add(path.Data()))
    {
      Error(caller, "Could not add matched tree %s to the chain", path.Data());
      return false;
    }
  }
  return true;
}

}

#endif
