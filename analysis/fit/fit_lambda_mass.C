#ifdef __CLING__
R__LOAD_LIBRARY(libRooFit)
#endif
#include "../include/mass_fit_results.h"

void fit_lambda_mass(const char *input = lambda_ks_jet::default_dataset, double jet_radius = 0.4,
                  const char *matching_dir = nullptr, const char *output_dir = nullptr,
                  double pt_min = 0.0, double pt_max = 10.0, int min_entries = 100,
                  double cone_max = 0.4, bool split_jet_pt = false, const char *run_list = nullptr)
{
  const auto bins = lambda_ks_jet::pt_binning("fit_lambda_mass", pt_min, pt_max, min_entries);
  lambda_ks_jet::fit_matched_regions("fit_lambda_mass", input, matching_dir, output_dir, jet_radius,
                                   false, bins, min_entries, cone_max, split_jet_pt, run_list);
}
