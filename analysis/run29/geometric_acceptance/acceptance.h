#pragma once
#include "../mc/reader.h"
#include "../include/jet_mass_spectra.h"
#include <cmath>

namespace lfmc
{
// Pseudorapidity is used for the mother fiducial selection.
// Never cut on the truth daughters when selecting the final reco numerator.
inline double pseudorapidity(double px, double py, double pz)
{
  const double pt = std::hypot(px, py);
  return pt > 0 ? std::asinh(pz / pt) : NAN;
}

// A applies the mother eta cut. Never apply an eta cut on the daughters.
inline bool accepted(const Mother &m, double min_pt)
{
  if (!(std::abs(pseudorapidity(m.px,m.py,m.pz)) < lambda_ks_jet::v0_eta_acceptance)) return false;
  if (min_pt == 0.) return true;
  for (const Daughter &d : m.d)
    if (!(std::hypot(d.px,d.py) >= min_pt)) return false;
  return true;
}
}
