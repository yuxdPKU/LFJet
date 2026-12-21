#pragma once
#include <cmath>
#include <limits>

namespace lfmc
{
inline constexpr double vertex_max_cm = 10.;
inline constexpr double missing_z = std::numeric_limits<double>::quiet_NaN();
inline bool in_vertex_window(double z)
{
  return std::isfinite(z) && std::abs(z) <= vertex_max_cm;
}
inline constexpr int vertex_schema = 3;
inline constexpr char match_selection[] = "run29-eta07-v0eta11-truthProductionZ10-kfpPVZ10-v3";
}
