#pragma once
#include "../mc/reader.h"
#include <cmath>
#include <vector>

namespace lfmc
{
// Store both legs for candidate selection. BC and silicon cuts must not
// remove a reconstructed pair from the tracking numerator M.
struct TrackPair
{
  Link first, second;
};
struct Tracking
{
  bool covered = false;
  std::vector<TrackPair> pairs;
};

inline Tracking track_pairs(const Mother &m, const Event &event, double threshold)
{
  Tracking result;
  auto left = event.links.find(m.d[0].id), right = event.links.find(m.d[1].id);
  if (left == event.links.end() || right == event.links.end()) return result;
  result.covered = true;
  for (const auto &a : left->second)
    for (const auto &b : right->second)
    {
      if (a.id == b.id || !(a.weight > threshold && b.weight > threshold) ||
          !std::isfinite(a.weight) || !std::isfinite(b.weight)) continue;
      result.pairs.push_back({a,b});
    }
  return result;
}
}
