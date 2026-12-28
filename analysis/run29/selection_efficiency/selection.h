#pragma once
#include "../tracking_efficiency/matching.h"
#include "../include/jet_mass_spectra.h"
#include <tuple>
#include <set>

namespace lfmc
{
inline int fit_mass_bin(int pdg,float mass)
{
  using namespace lambda_ks_jet;
  const bool ks = pdg == 310;
  const double lo = ks ? ks_fit_mass_min : lambda_fit_mass_min;
  const double hi = ks ? ks_fit_mass_max : lambda_fit_mass_max;
  if (!(mass>=lo && mass<hi)) return -1;
  return std::min(mass_bins-1,int(mass_bins*(mass-lo)/(hi-lo)));
}

inline int mass_bin(const Candidate &c)
{
  // Reject on the candidate-specific reconstructed PV before resolving clones.
  if (!in_vertex_window(c.primary_vertex_z) || !c.bc0 || !c.silicon || !std::isfinite(c.pt) || !(std::abs(c.eta)<lambda_ks_jet::v0_eta_acceptance) ||
      !std::isfinite(c.phi)) return -1;
  return fit_mass_bin(c.pdg,c.mass);
}

inline float score(const Candidate &c, const Mother &m, const Tracking &tracks)
{
  if (c.pdg != m.pdg || mass_bin(c) < 0) return -1;
  float best = -1;
  for (const auto &[a,b] : tracks.pairs)
  {
    if (!a.bc0 || !b.bc0 || !a.silicon || !b.silicon) continue;
    for (int j : {0,1})
      if (a.id == c.id[j] && b.id == c.id[1-j] &&
          m.d[0].pdg == c.daughter_pdg[j] && m.d[1].pdg == c.daughter_pdg[1-j])
        best = std::max(best,a.weight+b.weight);
  }
  return best;
}

struct Selection
{
  std::vector<Tracking> tracks;
  std::vector<const Candidate*> selected;
  int alternatives = 0;
};

// Deduplicate the efficiency numerator. Prefer larger summed cluster
// contribution, never mass proximity. A reconstructed track is used once.
inline Selection select(const Event &event, double threshold)
{
  Selection result;
  result.selected.resize(event.mothers.size(),nullptr);
  std::vector<std::tuple<float,std::size_t,std::size_t>> edges;
  for (std::size_t i=0; i<event.mothers.size(); ++i)
  {
    const auto &m = event.mothers[i];
    result.tracks.push_back(track_pairs(m,event,threshold));
    if (result.tracks.back().pairs.empty()) continue;
    for (std::size_t j=0; j<event.candidates.size(); ++j)
    {
      const float w = score(event.candidates[j],m,result.tracks.back());
      if (w >= 0) edges.emplace_back(-w,i,j);
    }
  }
  std::sort(edges.begin(),edges.end());
  std::set<unsigned> used;
  for (const auto &[negative_weight,i,j] : edges)
  {
    const Candidate &c = event.candidates[j];
    if (result.selected[i] || used.count(c.id[0]) || used.count(c.id[1]))
    {
      ++result.alternatives;
      continue;
    }
    result.selected[i] = &c;
    used.insert(c.id[0]);
    used.insert(c.id[1]);
  }
  return result;
}
}
