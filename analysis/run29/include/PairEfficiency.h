#pragma once
#include <algorithm>
#include <cmath>
#include <stdexcept>
#include <string>

namespace lfmcplot {
// Only the mother is tested. The accepted V0 is matched without imposing
// daughter eta cuts. A contained reference cone already implies this window.
inline bool contained(const std::string& region)
{
  return region=="JC" || region=="PC" || region=="PC+" || region=="PC-";
}

// Pair is nested in A, so Cov(Pair,A) is sumw2_Pair. Evaluate the equivalent
// nonnegative form to avoid cancellation at the endpoints of the efficiency.
inline double pair_over_acceptance_error(double pair, double a, double w2pair, double w2a)
{
  if (!(a>0.) || !(w2a>0.) || !std::isfinite(a) || !std::isfinite(w2a) ||
      !std::isfinite(pair) || !std::isfinite(w2pair) || pair<0. || w2pair<0. ||
      pair>a+1.e-9*std::max(1.,a) || w2pair>w2a+1.e-9*std::max(1.,w2a))
    throw std::runtime_error("Invalid weighted Pair/A counts");
  const double r=pair/a;
  return std::sqrt((1.-r)*(1.-r)*w2pair + r*r*std::max(0.,w2a-w2pair))/a;
}

// Compatibility for historical controls whose truth sample is already fiducial.
inline double pair_over_truth_error(double pair, double t, double w2pair, double w2t)
{
  return pair_over_acceptance_error(pair,t,w2pair,w2t);
}
}
