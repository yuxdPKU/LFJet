#ifndef LAMBDA_KS_JET_PPG16_RATIO_H
#define LAMBDA_KS_JET_PPG16_RATIO_H

#include <array>
#include <limits>

namespace lambda_ks_jet::ppg16
{
inline constexpr char result_date[] = "6/5/2026";
inline constexpr char source[] = "sPHENIX Internal, Run-25, 200 GeV pp, PPG-16";
inline constexpr char source_axis_label[] = "Lambda0/(2 K_S0)";
inline constexpr double unresolved = std::numeric_limits<double>::quiet_NaN();

struct Point
{
  double pt_low, pt, pt_high;   // GeV/c
  double ratio;
  double error_low, error_high; // Outer extent of the visible blue uncertainty marks.
  double capped_bar_half_height, box_half_height;
};

// Approximate pixel digitization. The first four points do not resolve the bar and box separately.
// The bar and box describe the displayed geometry; their statistical/systematic definitions are not given in the source.
inline constexpr std::array<Point, 15> points{{
    {0.60, 0.65, 0.70, 0.170, 0.096, 0.099, unresolved, unresolved},
    {0.70, 0.75, 0.80, 0.267, 0.066, 0.065, unresolved, unresolved},
    {0.80, 0.85, 0.90, 0.283, 0.051, 0.053, unresolved, unresolved},
    {0.90, 0.95, 1.00, 0.304, 0.049, 0.049, unresolved, unresolved},
    {1.00, 1.05, 1.10, 0.333, 0.053, 0.050, 0.013, 0.051},
    {1.10, 1.15, 1.20, 0.308, 0.049, 0.048, 0.013, 0.048},
    {1.20, 1.25, 1.30, 0.318, 0.048, 0.049, 0.015, 0.048},
    {1.30, 1.35, 1.40, 0.296, 0.043, 0.045, 0.017, 0.043},
    {1.40, 1.45, 1.50, 0.318, 0.043, 0.046, 0.020, 0.045},
    {1.50, 1.65, 1.80, 0.290, 0.038, 0.038, 0.015, 0.037},
    {1.80, 1.95, 2.10, 0.254, 0.032, 0.033, 0.020, 0.032},
    {2.10, 2.25, 2.40, 0.232, 0.035, 0.033, 0.029, 0.033},
    {2.40, 2.55, 2.70, 0.260, 0.043, 0.042, 0.042, 0.037},
    {2.70, 2.85, 3.00, 0.125, 0.032, 0.032, 0.031, 0.016},
    {3.00, 3.50, 4.00, 0.229, 0.065, 0.068, 0.065, 0.013}
}};
}

#endif
