#pragma once
#include "../mc/reader.h"
#include "../include/jet_mass_spectra.h"
#include <cmath>

namespace lfmc
{
// A truth-level angular acceptance proxy, conditional on a saved charged decay.
// Never cut on the truth daughters when selecting the final reco numerator.
inline double pseudorapidity(double px, double py, double pz)
{
  const double pt = std::hypot(px, py);
  return pt > 0 ? std::asinh(pz / pt) : NAN;
}

inline bool accepted(const Mother &m, double min_pt)
{
  for (const Daughter &d : m.d)
    if (!(std::abs(pseudorapidity(d.px,d.py,d.pz)) < lambda_ks_jet::v0_eta_acceptance &&
          std::hypot(d.px,d.py) >= min_pt)) return false;
  return true;
}
}
