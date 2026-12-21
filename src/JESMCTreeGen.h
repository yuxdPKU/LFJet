// Tell emacs that this is a C++ source
//  -*- C++ -*-.
#ifndef JESMCTREEGEN_H
#define JESMCTREEGEN_H

#include <map>
#include <string>
#include <vector>
#include <limits>

#include <TFile.h>
#include <TTree.h> 

#include <fun4all/SubsysReco.h>

class PHCompositeNode;

class JESMCTreeGen : public SubsysReco
{
 public:
  JESMCTreeGen(const std::string &name = "JESMCTreeGen", const std::string &outfilename = "output.root");
  ~JESMCTreeGen() override = default;
  int Init(PHCompositeNode *topNode) override;
  int process_event(PHCompositeNode *topNode) override;
  int ResetEvent(PHCompositeNode *topNode) override;
  int End(PHCompositeNode *topNode) override;

  // ********** Setters ********** //
  void SetVerbosity(int verbo) {verbosity = verbo;}
  void DoUnsubJet_radius(std::vector<float> radius_vector) {doUnsubJet_radius.clear(); doUnsubJet_radius = radius_vector;}
  void DoTruthJet_radius(std::vector<float> radius_vector) {doTruthJet_radius.clear(); doTruthJet_radius = radius_vector;}

  // ********** Functions ********** //
  void Initialize_event();
  void Initialize_z_vertex();
  void Initialize_jet(std::string jet_prefix , float radius);
  void Fill_event(PHCompositeNode *topNode);
  void Fill_z_vertex(PHCompositeNode *topNode);
  void Fill_truth_z_vertex(PHCompositeNode *topNode);
  void Fill_recojet(PHCompositeNode *topNode, std::string jet_prefix, std::string node_prefix, float radius);
  void Fill_truthjet(PHCompositeNode *topNode, float radius);
  void Reset_jet();
  
 private:
  void Fill_jet_vertex_category(PHCompositeNode *topNode);

  // ********** General variables ********** //
  TFile *file{nullptr};
  TTree *tree{nullptr};
  std::string foutname{"output.root"};
  int verbosity{0};
  int ievent{0};
  // Operation flags.
  std::vector<float> doUnsubJet_radius{0.2, 0.3, 0.4, 0.5, 0.6, 0.7, 0.8};
  std::vector<float> doTruthJet_radius{0.2, 0.3, 0.4, 0.5, 0.6, 0.7, 0.8};

  // ********** Tree variables ********** //
  // Vertex information.
  // float z_vertex{std::numeric_limits<float>::quiet_NaN()};
  int n_svtx_mbd_vertices{0};
  int n_svtx_only_vertices{0};
  int n_mbd_only_vertices{0};
  float truth_z_vertex{std::numeric_limits<float>::quiet_NaN()};
  bool reco_has_zvtx{false};
  std::string reco_zvtx_type;
  // Composition of the global vertex used for jets: 0 SVTX+MBD, 1 MBD-only, 2 SVTX-only.
  int reco_zvtx_category{-1};
  float reco_zvtx{std::numeric_limits<float>::quiet_NaN()};
  // Jet general information.
  std::map<std::string, std::vector<float>> jet_e_map={};
  std::map<std::string, std::vector<float>> jet_et_map={};
  std::map<std::string, std::vector<float>> jet_pt_map={};
  std::map<std::string, std::vector<float>> jet_eta_map={};
  std::map<std::string, std::vector<float>> jet_phi_map={};
  std::map<std::string, std::vector<float>> jet_calibpt_map={};
  std::map<std::string, std::vector<float>> jet_calo_frac_map={};
  // Event information
  int run_id;
  int event_id;
};

#endif