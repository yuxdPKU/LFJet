#pragma once

#include "vertex_window.h"
#include <functional>
#include <map>
#include <memory>
#include <string>
#include <vector>

namespace lfmc
{
struct MatchEvent
{
  int segment = -1, event = -1;
  double lead_truth_pt = 0., max_raw_pt = 0.;
  bool has_reco_jets = false, truth_ref = false, reco_ref = false;
  float truth_jet_pt = 0.f, truth_jet_eta = 0.f, truth_jet_phi = 0.f;
  float reco_jet_pt = 0.f, reco_jet_eta = 0.f, reco_jet_phi = 0.f;
  int alternatives = 0;
  std::map<std::string, int> qa;
};

struct MatchedV0
{
  double truth_production_z = missing_z;
  float reco_pv_z = missing_z;
  int mother_id = 0, pdg = 0, primary_id = 0, parent_id = 0, parent_pdg = 0, xi_origin = 0;
  bool xi_root = false, covered = false, pair = false, selected = false;
  bool silicon_pair = false, silicon_bc0 = false;
  double px = 0., py = 0., pz = 0., e = 0.;
  int daughter_id[2]{}, daughter_pdg[2]{};
  float daughter_px[2]{}, daughter_py[2]{}, daughter_pz[2]{}, daughter_e[2]{};
  unsigned reco_id[2]{};
  float reco_pt = 0.f, reco_eta = 0.f, reco_phi = 0.f, reco_mass = 0.f;
  int truth_region = 0, reco_region = 0;
  float truth_dr = 0.f, reco_dr = 0.f;
};

struct MatchedOS
{
  int pdg = 0;
  unsigned id[2]{};
  bool selected = false;
  float pt = 0.f, eta = 0.f, phi = 0.f, mass = 0.f;
  int region = 0;
  float dr = 0.f;
  float reco_pv_z = missing_z;
};

class MatchWriter
{
 public:
  MatchWriter(const std::string& path, const std::string& sample, const std::string& digest, double min_weight);
  ~MatchWriter();
  void write(const MatchEvent&, const std::vector<MatchedV0>&, const std::vector<MatchedOS>&);
  void finish();

 private:
  struct Impl;
  std::unique_ptr<Impl> impl_;
};

void read_match(const std::string& path, const std::string& sample, const std::string& digest,
                double min_weight,
                const std::function<void(const MatchEvent&, const std::vector<MatchedV0>&,
                                         const std::vector<MatchedOS>&)>& consume);
}
