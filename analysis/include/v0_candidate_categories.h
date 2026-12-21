#ifndef LAMBDA_KS_JET_V0_CANDIDATE_CATEGORIES_H
#define LAMBDA_KS_JET_V0_CANDIDATE_CATEGORIES_H

#include <array>
#include <cmath>

namespace lambda_ks_jet
{
// KFParticle candidate primary vertex in cm, independent of the jet vertex.
inline constexpr char kPVSelection[] = "abs(primary_vertex_z)<10";
inline bool pass_pv(float z)
{
  return std::isfinite(z) && std::abs(z) < 10.f;
}

// Shared bin edges for V0 QA, fit spectra, and yield plots.
inline constexpr std::array<double, 9> v0_pt_edges = {0.5, 0.8, 1.1, 1.4, 1.8, 2.2, 3.0, 4.0, 5.0};

inline int v0_pt_bin(double pt)
{
  for (std::size_t i = 0; i + 1 < v0_pt_edges.size(); ++i)
    if (pt > v0_pt_edges[i] && pt < v0_pt_edges[i + 1]) return static_cast<int>(i);
  return -1;
}

enum class SiliconCategory { Inclusive, Match, Unmatch, Mix };

inline constexpr std::array<SiliconCategory, 4> silicon_categories = {
    SiliconCategory::Inclusive, SiliconCategory::Match, SiliconCategory::Unmatch, SiliconCategory::Mix};

inline constexpr int silicon_index(SiliconCategory category)
{
  return static_cast<int>(category);
}

inline constexpr const char *silicon_name(SiliconCategory category)
{
  constexpr const char *names[] = {"inclusive", "match", "unmatch", "mix"};
  return names[silicon_index(category)];
}

inline SiliconCategory classify_silicon(unsigned int mvtx1, unsigned int mvtx2,
                                         unsigned int intt1, unsigned int intt2)
{
  if (mvtx1 > 0 && mvtx2 > 0 && intt1 > 0 && intt2 > 0) return SiliconCategory::Match;
  if (mvtx1 == 0 && mvtx2 == 0 && intt1 == 0 && intt2 == 0) return SiliconCategory::Unmatch;
  return SiliconCategory::Mix;
}

enum Species { Combined, Lambda, LambdaBar };

inline Species identify_species(int first_pdg, int second_pdg)
{
  const bool first_is_proton = first_pdg == 2212 || first_pdg == -2212;
  const bool second_is_proton = second_pdg == 2212 || second_pdg == -2212;
  if (first_is_proton == second_is_proton) return Combined;
  const int proton_pdg = first_is_proton ? first_pdg : second_pdg;
  return proton_pdg == 2212 ? Lambda : LambdaBar;
}
}

#endif
