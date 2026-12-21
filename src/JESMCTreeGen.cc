#include "JESMCTreeGen.h"

// Vertex.
#include <globalvertex/GlobalVertex.h>
#include <globalvertex/GlobalVertexMap.h>
#include <globalvertex/MbdVertex.h>
#include <globalvertex/MbdVertexMap.h>

// Tower.
#include <calobase/TowerInfo.h>
#include <calobase/TowerInfov1.h>
#include <calobase/TowerInfov2.h>
#include <calobase/TowerInfov3.h>
#include <calobase/TowerInfoContainer.h>
#include <calobase/TowerInfoContainerv1.h>
#include <calobase/TowerInfoContainerv2.h>
#include <calobase/TowerInfoContainerv3.h>
#include <calobase/TowerInfoContainerv4.h>
#include <calobase/TowerInfoDefs.h>

// Cluster.
#include <calobase/RawCluster.h>
#include <calobase/RawClusterv1.h>
#include <calobase/RawClusterContainer.h>
#include <calobase/RawClusterUtility.h>
#include <calobase/RawTowerDefs.h>
#include <CLHEP/Vector/ThreeVector.h>

// Jet.
#include <jetbase/Jetv1.h>
#include <jetbase/Jetv2.h>
#include <jetbase/JetContainer.h>

// Truth particle.
#include <g4main/PHG4Particle.h>
#include <g4main/PHG4TruthInfoContainer.h>
#include <g4main/PHG4VtxPoint.h>
#include <TDatabasePDG.h>

// Event header information
#include <ffaobjects/EventHeader.h>

// Fun4All.
#include <fun4all/Fun4AllReturnCodes.h>
#include <fun4all/Fun4AllServer.h>

// Nodes.
#include <phool/PHCompositeNode.h>
#include <phool/getClass.h>
#include <phool/phool.h>
#include <phool/PHIODataNode.h>
#include <phool/PHNode.h>
#include <phool/PHNodeIterator.h>
#include <phool/PHObject.h>

// General.
#include <algorithm>
#include <cmath>
#include <cstdint>
#include <iostream>
#include <utility>

class PHCompositeNode;
class TowerInfoContainer;
class JESMCTreeGen;

JESMCTreeGen::JESMCTreeGen(const std::string &name, const std::string &outfilename)
  :SubsysReco(name)
{
  verbosity = 0;
  foutname = outfilename;
  std::cout << "JESMCTreeGen::JESMCTreeGen(const std::string &name) Calling ctor" << std::endl;
}

int JESMCTreeGen::Init(PHCompositeNode * /*topNode*/) {
  if (verbosity > 0) std::cout << "Processing initialization: CaloEmulatorTreeMaker::Init(PHCompositeNode *topNode)" << std::endl;
  file = new TFile( foutname.c_str(), "RECREATE");
  tree = new TTree("jettree","TTree for JES calibration");

  // Event information
  Initialize_event();
  // Vertex information.
  Initialize_z_vertex();
  // Jet information.
  for (int ir = 0; ir < static_cast<int>(doUnsubJet_radius.size()); ir++) {
    Initialize_jet("unsubjet", doUnsubJet_radius[ir]);
  }
  for (int ir = 0; ir < static_cast<int>(doTruthJet_radius.size()); ir++) {
    Initialize_jet("truthjet", doTruthJet_radius[ir]);
  }

  ievent = 0;
  return Fun4AllReturnCodes::EVENT_OK;
}

int JESMCTreeGen::process_event(PHCompositeNode *topNode) {
  if (verbosity > 0) {
    if (ievent%100 == 0) std::cout << "Processing event " << ievent << std::endl;
  }

  // Event information.
  Fill_event(topNode);
  // Vertex information.
  Fill_z_vertex(topNode);
  Fill_truth_z_vertex(topNode);
  // Jet information.
  for (int ir = 0; ir < static_cast<int>(doUnsubJet_radius.size()); ir++) {
    Fill_recojet(topNode, "unsubjet", "unsubtracted", doUnsubJet_radius[ir]);
  }
  for (int ir = 0; ir < static_cast<int>(doTruthJet_radius.size()); ir++) {
    Fill_truthjet(topNode, doTruthJet_radius[ir]); // Only 0.2 - 0.8 are produced.
  }
  Fill_jet_vertex_category(topNode);

  tree->Fill();
  ievent++;
  return Fun4AllReturnCodes::EVENT_OK;
}

int JESMCTreeGen::ResetEvent(PHCompositeNode * /*topNode*/) {
  if (Verbosity() > 1) std::cout << "Resetting the tree branches" << std::endl;

  Reset_jet();

  return Fun4AllReturnCodes::EVENT_OK;
}

int JESMCTreeGen::End(PHCompositeNode * /*topNode*/) {
  if (verbosity > 0) std::cout << "Processing end: CaloEmulatorTreeMaker::End(PHCompositeNode *topNode)" << std::endl;
  file->cd();
  tree->Write();
  file->Close();
  delete file;
  if (verbosity > 0) std::cout << "CaloEmulatorTreeMaker complete." << std::endl;
  return Fun4AllReturnCodes::EVENT_OK;
}

////////// ********** Initialize functions ********** //////////
void JESMCTreeGen::Initialize_event() {
  tree->Branch("run_id", &run_id, "run_id/I");
  tree->Branch("event_id", &event_id, "event_id/I");
}

void JESMCTreeGen::Initialize_z_vertex() {
  // tree->Branch("z_vertex", &z_vertex, "z_vertex/F");
  tree->Branch("n_svtx_mbd_vertices", &n_svtx_mbd_vertices, "n_svtx_mbd_vertices/I");
  tree->Branch("n_svtx_only_vertices", &n_svtx_only_vertices, "n_svtx_only_vertices/I");
  tree->Branch("n_mbd_only_vertices", &n_mbd_only_vertices, "n_mbd_only_vertices/I");
  tree->Branch("truth_z_vertex", &truth_z_vertex, "truth_z_vertex/F");
  tree->Branch("reco_has_zvtx", &reco_has_zvtx, "reco_has_zvtx/O");
  tree->Branch("reco_zvtx_type", &reco_zvtx_type);
  tree->Branch("reco_zvtx_category", &reco_zvtx_category, "reco_zvtx_category/I");
  tree->Branch("reco_zvtx", &reco_zvtx, "reco_zvtx/F");
}

void JESMCTreeGen::Initialize_jet(std::string jet_prefix , float radius) {
  // Prefix for the jet.
  std::string vector_prefix = jet_prefix + "0" + std::to_string((int)(radius * 10)) + "_";
  // Jet general information.
  std::string jet_e_vectorname = vector_prefix + "e"; jet_e_map[jet_e_vectorname] = std::vector<float>(); tree->Branch(jet_e_vectorname.c_str(), &jet_e_map[jet_e_vectorname]);
  std::string jet_et_vectorname = vector_prefix + "et"; jet_et_map[jet_et_vectorname] = std::vector<float>(); tree->Branch(jet_et_vectorname.c_str(), &jet_et_map[jet_et_vectorname]);
  std::string jet_pt_vectorname = vector_prefix + "pt"; jet_pt_map[jet_pt_vectorname] = std::vector<float>(); tree->Branch(jet_pt_vectorname.c_str(), &jet_pt_map[jet_pt_vectorname]);
  std::string jet_eta_vectorname = vector_prefix + "eta"; jet_eta_map[jet_eta_vectorname] = std::vector<float>(); tree->Branch(jet_eta_vectorname.c_str(), &jet_eta_map[jet_eta_vectorname]);
  std::string jet_phi_vectorname = vector_prefix + "phi"; jet_phi_map[jet_phi_vectorname] = std::vector<float>(); tree->Branch(jet_phi_vectorname.c_str(), &jet_phi_map[jet_phi_vectorname]);
  // Jet tower information.
  if (jet_prefix != "truthjet") {
    std::string jet_calibpt_vectorname = vector_prefix + "pt_calib"; jet_calibpt_map[jet_calibpt_vectorname] = std::vector<float>(); tree->Branch(jet_calibpt_vectorname.c_str(), &jet_calibpt_map[jet_calibpt_vectorname]);
    std::string jet_emcal_frac_vectorname = vector_prefix + "emcal_frac"; jet_calo_frac_map[jet_emcal_frac_vectorname] = std::vector<float>(); tree->Branch(jet_emcal_frac_vectorname.c_str(), &jet_calo_frac_map[jet_emcal_frac_vectorname]);
    std::string jet_ihcal_frac_vectorname = vector_prefix + "ihcal_frac"; jet_calo_frac_map[jet_ihcal_frac_vectorname] = std::vector<float>(); tree->Branch(jet_ihcal_frac_vectorname.c_str(), &jet_calo_frac_map[jet_ihcal_frac_vectorname]);
    std::string jet_ohcal_frac_vectorname = vector_prefix + "ohcal_frac"; jet_calo_frac_map[jet_ohcal_frac_vectorname] = std::vector<float>(); tree->Branch(jet_ohcal_frac_vectorname.c_str(), &jet_calo_frac_map[jet_ohcal_frac_vectorname]);
  }
}

////////// ********** Fill functions ********** //////////
void JESMCTreeGen::Fill_event(PHCompositeNode *topNode) {
  EventHeader* eventheader = findNode::getClass<EventHeader>(topNode, "EventHeader");
  if (eventheader) {
    run_id = eventheader->get_RunNumber();
    event_id = eventheader->get_EvtSequence();
  } else {
    std::cout << "EventHeader is missing" << std::endl;
  }
}

void JESMCTreeGen::Fill_z_vertex(PHCompositeNode *topNode) {
  /*
  z_vertex = -999;
  GlobalVertexMap *vertexmap = findNode::getClass<GlobalVertexMap>(topNode, "GlobalVertexMap");
  if (vertexmap) {
    if (!vertexmap->empty()) {
      // Search every GlobalVertexMap entry for the MBD vertex.
      for (auto mapiter = vertexmap->begin(); mapiter != vertexmap->end(); ++mapiter) {
        GlobalVertex *vtx = mapiter->second;
        if (!vtx) continue;
        for (auto iter = vtx->begin_vertexes(); iter != vtx->end_vertexes(); ++iter) {
          const auto &[type, vertexVec] = *iter;
          if (type != GlobalVertex::MBD) continue;
          for (const auto *vertex : vertexVec) {
            if (!vertex) continue;
            z_vertex = vertex->get_z();
          }
        }
      }
    } else {
      std::cout << "GlobalVertexMap is empty" << std::endl;
    }
  } else {
    std::cout << "GlobalVertexMap is missing" << std::endl;
  }
  */

  n_svtx_mbd_vertices = 0;
  n_svtx_only_vertices = 0;
  n_mbd_only_vertices = 0;

  const auto *vertexmap = findNode::getClass<GlobalVertexMap>(topNode, "GlobalVertexMap");
  if (!vertexmap) {
    return;
  }

  for (const auto &entry : *vertexmap) {
    const auto *vertex = entry.second;
    if (!vertex) {
      continue;
    }

    const bool has_svtx = vertex->count_vtxs(GlobalVertex::SVTX) > 0;
    const bool has_mbd = vertex->count_vtxs(GlobalVertex::MBD) > 0;
    if (has_svtx && has_mbd) {
      ++n_svtx_mbd_vertices;
    } else if (has_svtx) {
      ++n_svtx_only_vertices;
    } else if (has_mbd) {
      ++n_mbd_only_vertices;
    }
  }
}

void JESMCTreeGen::Fill_truth_z_vertex(PHCompositeNode *topNode) {
  truth_z_vertex = -999;
  PHG4TruthInfoContainer *truthinfo = findNode::getClass<PHG4TruthInfoContainer>(topNode, "G4TruthInfo");
  if (truthinfo) {
    PHG4VtxPoint *vtxp = truthinfo->GetPrimaryVtx(truthinfo->GetPrimaryVertexIndex());
    if (vtxp) {
      truth_z_vertex = vtxp->get_z();
    } else {
      std::cout << "Primary vertex is missing in PHG4TruthInfoContainer" << std::endl;
    }
  } else {
    std::cout << "G4TruthInfo is missing" << std::endl;
  }
}

void JESMCTreeGen::Fill_jet_vertex_category(PHCompositeNode *topNode) {
  if (!reco_has_zvtx || !std::isfinite(reco_zvtx)) {
    return;
  }

  auto *vertexmap = findNode::getClass<GlobalVertexMap>(topNode, "GlobalVertexMap");
  if (!vertexmap) {
    return;
  }

  GlobalVertex::VTXTYPE type;
  if (reco_zvtx_type == "SVTX") {
    type = GlobalVertex::SVTX;
  } else if (reco_zvtx_type == "MBD") {
    type = GlobalVertex::MBD;
  } else {
    return;
  }

  // TowerJetInput uses the first vertex returned for the configured type.
  const auto candidates = vertexmap->get_gvtxs_with_type({type});
  if (candidates.empty() || !candidates.front() || candidates.front()->get_z() != reco_zvtx) {
    return;
  }
  const auto *vertex = candidates.front();
  const bool has_svtx = vertex->count_vtxs(GlobalVertex::SVTX) > 0;
  const bool has_mbd = vertex->count_vtxs(GlobalVertex::MBD) > 0;
  if (has_svtx && has_mbd) {
    reco_zvtx_category = 0;
  } else if (has_mbd) {
    reco_zvtx_category = 1;
  } else if (has_svtx) {
    reco_zvtx_category = 2;
  }
}

void JESMCTreeGen::Fill_recojet(PHCompositeNode *topNode, std::string jet_prefix, std::string node_prefix, float radius) {
  // Set vector name prefix for the jet map.
  std::string vector_prefix = jet_prefix + "0" + std::to_string((int)(radius * 10)) + "_";
  // Get the jet container.
  std::string nodename = "AntiKt_" + node_prefix + "_r0" + std::to_string((int)(radius * 10));
  std::string calibnodename = "AntiKt_" + node_prefix + "_r0" + std::to_string((int)(radius * 10)) + "_calib";
  JetContainer* _jets = findNode::getClass<JetContainer>(topNode, nodename);
  if (!_jets) std::cout << "JetContainer for " << nodename << " is missing" << std::endl;
  JetContainer* _calibjets = findNode::getClass<JetContainer>(topNode, calibnodename);
  if (!_calibjets) std::cout << "JetContainer for " << calibnodename << " is missing" << std::endl;

  if (_jets) {
    reco_has_zvtx = _jets->has_zvertex();
    reco_zvtx_type = _jets->get_vertex_type();
    reco_zvtx = _jets->get_vertex_z();
  }
  if (!_jets || !_calibjets) return;

  // Fill the jet information.
  std::vector<int> record_index = {};
  int index_counter = 0;
  for (auto _calibjet : *_calibjets) {
    if (_calibjet->get_pt() < 5) {
      index_counter++;
      continue;
    }
    record_index.push_back(index_counter);
    index_counter++;

    jet_calibpt_map[vector_prefix+"pt_calib"].push_back(_calibjet->get_pt());
  }

  index_counter = 0;
  for (auto _jet : *_jets) {
    if (std::find(record_index.begin(), record_index.end(), index_counter) == record_index.end()) {
      index_counter++;
      continue;
    }
    index_counter++;

    jet_e_map[vector_prefix+"e"].push_back(_jet->get_e());
    jet_et_map[vector_prefix+"et"].push_back(_jet->get_et());
    jet_pt_map[vector_prefix+"pt"].push_back(_jet->get_pt());
    jet_eta_map[vector_prefix+"eta"].push_back(_jet->get_eta());
    jet_phi_map[vector_prefix+"phi"].push_back(_jet->get_phi());
    jet_calo_frac_map[vector_prefix+"emcal_frac"].push_back(_jet->get_emcal_frac());
    jet_calo_frac_map[vector_prefix+"ihcal_frac"].push_back(_jet->get_ihcal_frac());
    jet_calo_frac_map[vector_prefix+"ohcal_frac"].push_back(_jet->get_ohcal_frac());
  }
}

void JESMCTreeGen::Fill_truthjet(PHCompositeNode *topNode, float radius) {
  // Set vector name prefix for the jet map.
  std::string vector_prefix = "truthjet0" + std::to_string((int)(radius * 10)) + "_";
  // Get the jet container.
  std::string nodename = "AntiKt_Truth_r0" + std::to_string((int)(radius * 10));
  JetContainer* _truth_jets = findNode::getClass<JetContainer>(topNode, nodename);
  if (!_truth_jets) {
    std::cout << "JetContainer for " << nodename << " is missing" << std::endl;
    return;
  }
  for (auto _truthjet : *_truth_jets) {
    if (_truthjet->get_eta() < -2 || _truthjet->get_eta() > 2 || _truthjet->get_pt() < 5 || _truthjet->get_pt() > 200) continue; // Cut for truth jets.
    jet_e_map[vector_prefix+"e"].push_back(_truthjet->get_e());
    jet_et_map[vector_prefix+"et"].push_back(_truthjet->get_et());
    jet_pt_map[vector_prefix+"pt"].push_back(_truthjet->get_pt());
    jet_eta_map[vector_prefix+"eta"].push_back(_truthjet->get_eta());
    jet_phi_map[vector_prefix+"phi"].push_back(_truthjet->get_phi());
	}
}

////////// ********** Reset functions ********** //////////
void JESMCTreeGen::Reset_jet() {
  for (auto& entry : jet_e_map) entry.second.clear();
  for (auto& entry : jet_et_map) entry.second.clear();
  for (auto& entry : jet_pt_map) entry.second.clear();
  for (auto& entry : jet_eta_map) entry.second.clear();
  for (auto& entry : jet_phi_map) entry.second.clear();
  for (auto& entry : jet_calibpt_map) entry.second.clear();
  for (auto& entry : jet_calo_frac_map) entry.second.clear();
  reco_has_zvtx = false;
  reco_zvtx_type.clear();
  reco_zvtx_category = -1;
  reco_zvtx = std::numeric_limits<float>::quiet_NaN();
}