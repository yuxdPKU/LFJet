#include "LFJetMCTruthWriter.h"

#include <decayfinder/DecayFinderContainerBase.h>
#include <fun4all/Fun4AllReturnCodes.h>
#include <g4main/PHG4MCProcessDefs.h>
#include <g4main/PHG4Particle.h>
#include <g4main/PHG4TruthInfoContainer.h>
#include <g4main/PHG4VtxPoint.h>
#include <jetbase/Jet.h>
#include <jetbase/JetContainer.h>
#include <phhepmc/PHHepMCGenEvent.h>
#include <phhepmc/PHHepMCGenEventMap.h>
#include <phool/PHCompositeNode.h>
#include <phool/PHDataNode.h>
#include <phool/getClass.h>

#include <HepMC/GenEvent.h>
#include <HepMC/GenParticle.h>
#include <HepMC/GenVertex.h>
#include <HepMC/Units.h>

#include <TDirectory.h>
#include <TFile.h>
#include <TTree.h>

#include <cmath>
#include <iostream>
#include <limits>
#include <set>
#include <unordered_map>

LFJetMCTruthWriter::LFJetMCTruthWriter(const std::string& outputFile)
  : SubsysReco("LFJetMCTruthWriter")
  , m_outputFile(outputFile)
{
}

LFJetMCTruthWriter::~LFJetMCTruthWriter() = default;

void LFJetMCTruthWriter::setDecayFinderNames(const std::string& kshortName, const std::string& lambdaName)
{
  m_kshortFinderName = kshortName;
  m_lambdaFinderName = lambdaName;
}

void LFJetMCTruthWriter::setDaughterPDGIDs(const std::array<int, 2>& kshort,
                                           const std::array<int, 2>& lambda)
{
  m_kshortDaughterPDGs = kshort;
  m_lambdaDaughterPDGs = lambda;
}

void LFJetMCTruthWriter::DoTruthJet_radius(const std::vector<float>& radii)
{
  m_truthJetRadii = radii;
}

int LFJetMCTruthWriter::Init(PHCompositeNode* topNode)
{
  TDirectory::TContext directoryContext;
  m_file.reset(TFile::Open(m_outputFile.c_str(), "RECREATE"));
  if (!m_file || m_file->IsZombie())
  {
    std::cerr << Name() << " could not open " << m_outputFile << std::endl;
    return Fun4AllReturnCodes::ABORTRUN;
  }
  m_file->cd();

  // Pass the selected G4 IDs to the post-tracking writer in the same event.
  auto* daughters = new PHDataNode<std::vector<int>>(new std::vector<int>, "LFJetMCTruthDaughterIDs");
  if (!topNode->addNode(daughters))
  {
    delete daughters;
    return Fun4AllReturnCodes::ABORTRUN;
  }
  m_selectedDaughterIds = daughters->getData();

  m_jetTree = new TTree("truth_jet", "Truth jets and primary vertex per input event");
  m_key.branch(m_jetTree);
  m_jetTree->Branch("truth_pv_z", &m_truthPvZ);
  m_jetTree->Branch("has_truth_pv", &m_hasTruthPv);
  m_jetTree->Branch("hepmc_subevents", &m_hepmcSubevents);

  // Run 28 truth containers are named AntiKt_Truth_r02 through AntiKt_Truth_r08.
  for (float radius : m_truthJetRadii)
  {
    const int r10 = std::lround(radius * 10);
    if (r10 < 2 || r10 > 8 || std::abs(radius * 10 - r10) > 1.e-4f)
    {
      std::cerr << Name() << " unsupported truth jet radius " << radius << std::endl;
      return Fun4AllReturnCodes::ABORTRUN;
    }

    const std::string tag = "r0" + std::to_string(r10);
    auto [entry, inserted] = m_truthJets.try_emplace("AntiKt_Truth_" + tag);
    if (!inserted)
    {
      continue;
    }

    auto& jets = entry->second;
    const std::string prefix = "truth_jet_" + tag + "_";
    m_jetTree->Branch((prefix + "present").c_str(), &jets.present);
    m_jetTree->Branch((prefix + "id").c_str(), &jets.id);
    m_jetTree->Branch((prefix + "e").c_str(), &jets.energy);
    m_jetTree->Branch((prefix + "pt").c_str(), &jets.pt);
    m_jetTree->Branch((prefix + "eta").c_str(), &jets.eta);
    m_jetTree->Branch((prefix + "phi").c_str(), &jets.phi);
  }

  m_v0Tree = new TTree("truth_v0", "G4 V0s with complete charged two-body decays");
  m_key.branch(m_v0Tree);
  m_v0Tree->Branch("g4_mother_id", &m_motherId);
  m_v0Tree->Branch("g4_mother_pdg", &m_motherPdg);
  m_v0Tree->Branch("g4_mother_barcode", &m_motherBarcode);
  m_v0Tree->Branch("g4_primary_id", &m_primaryId);
  m_v0Tree->Branch("g4_parent_id", &m_parentId);
  m_v0Tree->Branch("g4_parent_pdg", &m_parentPdg);
  m_v0Tree->Branch("g4_parent_found", &m_parentFound);
  m_v0Tree->Branch("g4_is_primary", &m_isPrimary);
  m_v0Tree->Branch("g4_is_sphenix_primary", &m_isSphenixPrimary);
  m_v0Tree->Branch("g4_embedding_id", &m_embeddingId);
  m_v0Tree->Branch("g4_embedding_known", &m_embeddingKnown);
  m_v0Tree->Branch("g4_production_vertex_id", &m_productionVertex);
  m_v0Tree->Branch("g4_decay_vertex_id", &m_decayVertex);
  m_v0Tree->Branch("g4_production_vertex_xyz", m_productionPosition.data(), "g4_production_vertex_xyz[3]/D");
  m_v0Tree->Branch("g4_decay_vertex_xyz", m_decayPosition.data(), "g4_decay_vertex_xyz[3]/D");
  m_v0Tree->Branch("g4_mother_px", &m_motherPx);
  m_v0Tree->Branch("g4_mother_py", &m_motherPy);
  m_v0Tree->Branch("g4_mother_pz", &m_motherPz);
  m_v0Tree->Branch("g4_mother_e", &m_motherEnergy);
  m_v0Tree->Branch("g4_daughter_ids", &m_daughterIds);
  m_v0Tree->Branch("g4_daughter_pdgs", &m_daughterPdgs);
  m_v0Tree->Branch("g4_daughter_vertex_ids", &m_daughterVertices);
  m_v0Tree->Branch("g4_daughter_px", &m_daughterPx);
  m_v0Tree->Branch("g4_daughter_py", &m_daughterPy);
  m_v0Tree->Branch("g4_daughter_pz", &m_daughterPz);
  m_v0Tree->Branch("g4_daughter_e", &m_daughterEnergy);
  m_v0Tree->Branch("g4_target_decay", &m_targetDecay);
  m_v0Tree->Branch("g4_parent_chain_ids", &m_g4Ancestors);
  m_v0Tree->Branch("g4_parent_chain_pdgs", &m_g4AncestorPdgs);
  m_v0Tree->Branch("g4_chain_reaches_primary", &m_g4ChainReachesPrimary);
  m_v0Tree->Branch("g4_xi_pdg", &m_g4XiPdg);
  m_v0Tree->Branch("hepmc_anchor_id", &m_hepmcAnchorId);
  m_v0Tree->Branch("hepmc_anchor_barcode", &m_hepmcAnchorBarcode);
  m_v0Tree->Branch("hepmc_xi_pdg", &m_hepmcXiPdg);
  m_v0Tree->Branch("hepmc_ancestry_known", &m_hepmcAncestryKnown);
  m_v0Tree->Branch("xi_pdg", &m_xiPdg);
  m_v0Tree->Branch("xi_origin", &m_xiOrigin);

  m_generatedTree = new TTree("hepmc_v0", "Last-copy V0s in HepMC, for coverage checks");
  m_key.branch(m_generatedTree);
  m_generatedTree->Branch("embedding_id", &m_genEmbeddingId);
  m_generatedTree->Branch("barcode", &m_genBarcode);
  m_generatedTree->Branch("pdg", &m_genPdg);
  m_generatedTree->Branch("status", &m_genStatus);
  m_generatedTree->Branch("has_decay_vertex", &m_genHasDecayVertex);
  m_generatedTree->Branch("generator_px", &m_genPx);
  m_generatedTree->Branch("generator_py", &m_genPy);
  m_generatedTree->Branch("generator_pz", &m_genPz);
  m_generatedTree->Branch("generator_e", &m_genEnergy);

  m_decayTree = new TTree("decay_finder", "Target truth decays from DecayFinder");
  m_key.branch(m_decayTree);
  m_decayTree->Branch("decay_key", &m_decayKey);
  // The first element is the mother. These are the source IDs from the
  // DecayMap, not PHG4Particle track IDs.
  m_decayTree->Branch("decay_source_ids", &m_decaySourceIds);
  m_decayTree->Branch("decay_barcodes", &m_decayBarcodes);
  m_decayTree->Branch("decay_pdgs", &m_decayPdgs);

  return Fun4AllReturnCodes::EVENT_OK;
}

int LFJetMCTruthWriter::process_event(PHCompositeNode* topNode)
{
  m_selectedDaughterIds->clear();
  if (!m_key.read(topNode))
  {
    std::cerr << Name() << " could not identify the input event" << std::endl;
    return Fun4AllReturnCodes::ABORTRUN;
  }

  const auto* truth = findNode::getClass<PHG4TruthInfoContainer>(topNode, "G4TruthInfo");
  if (!truth)
  {
    std::cerr << Name() << " requires G4TruthInfo" << std::endl;
    return Fun4AllReturnCodes::ABORTRUN;
  }
  fillTruthJets(topNode);
  const auto* hepmc = findNode::getClass<PHHepMCGenEventMap>(topNode, "PHHepMCGenEventMap");

  if (!fillDecayMap(topNode, m_kshortFinderName) || !fillDecayMap(topNode, m_lambdaFinderName))
  {
    return Fun4AllReturnCodes::ABORTRUN;
  }

  fillEvent(*truth, hepmc);
  if (hepmc)
  {
    fillGenerated(*hepmc);
  }
  if (!fillGeantTruth(*truth, hepmc))
  {
    return Fun4AllReturnCodes::ABORTRUN;
  }

  return Fun4AllReturnCodes::EVENT_OK;
}

int LFJetMCTruthWriter::End(PHCompositeNode*)
{
  if (!m_file || m_file->IsZombie())
  {
    return Fun4AllReturnCodes::ABORTRUN;
  }

  int bytes = 0;
  {
    TDirectory::TContext directoryContext(m_file.get());
    bytes = m_file->Write();
  }
  const bool writeError = bytes <= 0 || m_file->TestBit(TFile::kWriteError);
  m_file->Close();
  if (writeError)
  {
    std::cerr << Name() << " could not write " << m_outputFile << std::endl;
    return Fun4AllReturnCodes::ABORTRUN;
  }

  return Fun4AllReturnCodes::EVENT_OK;
}

bool LFJetMCTruthWriter::isV0(int pdg)
{
  return pdg == 310 || std::abs(pdg) == 3122;
}

bool LFJetMCTruthWriter::isXi(int pdg)
{
  return std::abs(pdg) == 3312 || std::abs(pdg) == 3322;
}

bool LFJetMCTruthWriter::fillDecayMap(PHCompositeNode* topNode, const std::string& finder)
{
  const auto* map = findNode::getClass<DecayFinderContainerBase>(topNode, finder + "_DecayMap");
  if (!map)
  {
    std::cerr << Name() << " missing DecayMap for " << finder << std::endl;
    return false;
  }

  for (auto entry = map->begin(); entry != map->end(); ++entry)
  {
    m_decayKey = entry->first;
    m_decaySourceIds.clear();
    m_decayBarcodes.clear();
    m_decayPdgs.clear();
    for (const auto& [source, pdg] : entry->second)
    {
      m_decaySourceIds.push_back(source.first);
      m_decayBarcodes.push_back(source.second);
      m_decayPdgs.push_back(pdg);
    }
    if (m_decayTree->Fill() < 0)
    {
      std::cerr << Name() << " failed to write a DecayMap row" << std::endl;
      return false;
    }
  }
  return true;
}

void LFJetMCTruthWriter::fillTruthJets(PHCompositeNode* topNode)
{
  for (auto& [nodeName, output] : m_truthJets)
  {
    output.id.clear();
    output.energy.clear();
    output.pt.clear();
    output.eta.clear();
    output.phi.clear();

    auto* jets = findNode::getClass<JetContainer>(topNode, nodeName);
    output.present = jets != nullptr;
    if (!jets)
    {
      continue;
    }
    for (auto* jet : *jets)
    {
      if (!jet)
      {
        continue;
      }
      output.id.push_back(jet->get_id());
      output.energy.push_back(jet->get_e());
      output.pt.push_back(jet->get_pt());
      output.eta.push_back(jet->get_eta());
      output.phi.push_back(jet->get_phi());
    }
  }
}

void LFJetMCTruthWriter::fillEvent(const PHG4TruthInfoContainer& truth, const PHHepMCGenEventMap* hepmc)
{
  const auto& vertices = truth.GetVtxMap();
  const auto [primaryBegin, primaryEnd] = truth.GetPrimaryVtxRange();
  const auto vertex = primaryBegin != primaryEnd ? vertices.find(truth.GetPrimaryVertexIndex()) : vertices.end();
  m_hasTruthPv = vertex != vertices.end() && vertex->second;
  m_truthPvZ = m_hasTruthPv ? vertex->second->get_z() : std::numeric_limits<double>::quiet_NaN();
  m_hepmcSubevents = hepmc ? hepmc->size() : 0;

  m_jetTree->Fill();
}

bool LFJetMCTruthWriter::isLastCopy(const HepMC::GenParticle& particle)
{
  const auto* vertex = particle.end_vertex();
  if (!vertex)
  {
    return true;
  }
  for (auto it = vertex->particles_out_const_begin(); it != vertex->particles_out_const_end(); ++it)
  {
    if (*it && (*it)->pdg_id() == particle.pdg_id())
    {
      return false;
    }
  }
  return true;
}

void LFJetMCTruthWriter::fillGenerated(const PHHepMCGenEventMap& hepmc)
{
  for (const auto& [embedding, subevent] : hepmc)
  {
    const auto* event = subevent ? subevent->getEvent() : nullptr;
    if (!event)
    {
      continue;
    }
    const double scale = event->momentum_unit() == HepMC::Units::MEV ? 0.001 : 1.0;
    for (auto it = event->particles_begin(); it != event->particles_end(); ++it)
    {
      const auto* particle = *it;
      if (!particle || !isV0(particle->pdg_id()) || !isLastCopy(*particle))
      {
        continue;
      }
      m_genEmbeddingId = embedding;
      m_genBarcode = particle->barcode();
      m_genPdg = particle->pdg_id();
      m_genStatus = particle->status();
      m_genHasDecayVertex = particle->end_vertex() != nullptr;
      m_genPx = scale * particle->momentum().px();
      m_genPy = scale * particle->momentum().py();
      m_genPz = scale * particle->momentum().pz();
      m_genEnergy = scale * particle->momentum().e();
      m_generatedTree->Fill();
    }
  }
}

bool LFJetMCTruthWriter::fillGeantTruth(const PHG4TruthInfoContainer& truth, const PHHepMCGenEventMap* hepmc)
{
  // Index only V0 mothers. Keep all of their direct daughters for the channel check.
  std::map<int, Daughters> allDaughters;
  for (const auto& [id, particle] : truth.GetMap())
  {
    if (!particle || !isV0(particle->get_pid()))
    {
      continue;
    }

    // Include a K_S produced by a primary K0 or anti-K0, as in PPG-16.
    // Keep both primary and secondary Lambdas for the Xi feed-down measurement.
    if (particle->get_pid() == 310 && particle->get_track_id() != particle->get_primary_id())
    {
      const auto* parent = truth.GetParticle(particle->get_parent_id());
      if (!parent || std::abs(parent->get_pid()) != 311 ||
          parent->get_track_id() != parent->get_primary_id())
      {
        continue;
      }
    }
    allDaughters.try_emplace(id);
  }
  for (const auto& [id, particle] : truth.GetMap())
  {
    if (!particle || particle->get_parent_id() == 0)
    {
      continue;
    }
    auto parent = allDaughters.find(particle->get_parent_id());
    if (parent != allDaughters.end())
    {
      parent->second.push_back(particle);
    }
  }

  const auto [embedBegin, embedEnd] = truth.GetEmbeddedTrkIds();
  const std::unordered_map<int, int> embeddings(embedBegin, embedEnd);
  const auto [vertexEmbedBegin, vertexEmbedEnd] = truth.GetEmbeddedVtxIds();
  const std::unordered_map<int, int> vertexEmbeddings(vertexEmbedBegin, vertexEmbedEnd);
  for (const auto& [id, daughters] : allDaughters)
  {
    const auto* mother = truth.GetParticle(id);
    m_motherId = id;
    m_motherPdg = mother->get_pid();
    fillDaughters(daughters, truth);
    if (!m_targetDecay)
    {
      continue;
    }
    m_motherBarcode = mother->get_barcode();
    m_primaryId = mother->get_primary_id();
    m_parentId = mother->get_parent_id();
    const auto* parent = m_parentId != 0 ? truth.GetParticle(m_parentId) : nullptr;
    m_parentFound = parent != nullptr;
    m_parentPdg = parent ? parent->get_pid() : 0;
    m_isPrimary = truth.is_primary(mother);
    m_isSphenixPrimary = truth.is_sPHENIX_primary(mother);
    m_productionVertex = mother->get_vtx_id();
    m_motherPx = mother->get_px();
    m_motherPy = mother->get_py();
    m_motherPz = mother->get_pz();
    m_motherEnergy = mother->get_e();

    m_productionPosition = vertexPosition(truth, m_productionVertex);
    m_decayPosition = vertexPosition(truth, m_decayVertex);

    const auto* root = fillGeantAncestry(truth, *mother);
    const auto embed = embeddings.find(root ? root->get_track_id() : m_primaryId);
    const auto vertexEmbed = vertexEmbeddings.find(root ? root->get_vtx_id() : 0);
    const bool hasTrackEmbed = embed != embeddings.end();
    const bool hasVertexEmbed = root && vertexEmbed != vertexEmbeddings.end();
    m_embeddingKnown = (hasTrackEmbed || hasVertexEmbed) &&
                       (!hasTrackEmbed || !hasVertexEmbed || embed->second == vertexEmbed->second);
    m_embeddingId = !m_embeddingKnown ? 0 : (hasTrackEmbed ? embed->second : vertexEmbed->second);
    fillXiOrigin(root, hepmc);
    if (m_v0Tree->Fill() < 0)
    {
      std::cerr << Name() << " failed to write a V0 row" << std::endl;
      return false;
    }
    m_selectedDaughterIds->insert(m_selectedDaughterIds->end(), m_daughterIds.begin(), m_daughterIds.end());
  }
  return true;
}

std::array<double, 3> LFJetMCTruthWriter::vertexPosition(const PHG4TruthInfoContainer& truth, int vertexId)
{
  const auto& vertices = truth.GetVtxMap();
  const auto vertex = vertices.find(vertexId);
  if (vertex != vertices.end() && vertex->second)
  {
    return {vertex->second->get_x(), vertex->second->get_y(), vertex->second->get_z()};
  }

  const double missing = std::numeric_limits<double>::quiet_NaN();
  return {missing, missing, missing};
}

void LFJetMCTruthWriter::fillDaughters(const Daughters& daughters, const PHG4TruthInfoContainer& truth)
{
  m_daughterIds.clear();
  m_daughterPdgs.clear();
  m_daughterVertices.clear();
  m_daughterPx.clear();
  m_daughterPy.clear();
  m_daughterPz.clear();
  m_daughterEnergy.clear();
  m_targetDecay = false;
  m_decayVertex = 0;

  if (daughters.size() != 2)
  {
    return;
  }
  const int vertexId = daughters[0]->get_vtx_id();
  if (vertexId == 0 || vertexId != daughters[1]->get_vtx_id())
  {
    return;
  }
  const auto& vertices = truth.GetVtxMap();
  const auto vertex = vertices.find(vertexId);
  if (vertex == vertices.end() || !vertex->second ||
      vertex->second->get_process() != PHG4MCProcess::kPDecay)
  {
    return;
  }

  // Conjugate the Lambda decay and accept either ordering of its two daughters.
  const auto& channel = m_motherPdg == 310 ? m_kshortDaughterPDGs : m_lambdaDaughterPDGs;
  const int sign = m_motherPdg == -3122 ? -1 : 1;
  const int first = sign * channel[0];
  const int second = sign * channel[1];
  const int pdg0 = daughters[0]->get_pid();
  const int pdg1 = daughters[1]->get_pid();
  m_targetDecay = (pdg0 == first && pdg1 == second) || (pdg0 == second && pdg1 == first);
  if (!m_targetDecay)
  {
    return;
  }

  m_decayVertex = vertexId;
  for (const auto* daughter : daughters)
  {
    m_daughterIds.push_back(daughter->get_track_id());
    m_daughterPdgs.push_back(daughter->get_pid());
    m_daughterVertices.push_back(daughter->get_vtx_id());
    m_daughterPx.push_back(daughter->get_px());
    m_daughterPy.push_back(daughter->get_py());
    m_daughterPz.push_back(daughter->get_pz());
    m_daughterEnergy.push_back(daughter->get_e());
  }
}

const PHG4Particle* LFJetMCTruthWriter::fillGeantAncestry(const PHG4TruthInfoContainer& truth,
                                                          const PHG4Particle& mother)
{
  m_g4Ancestors.clear();
  m_g4AncestorPdgs.clear();
  m_g4XiPdg = 0;
  m_g4ChainReachesPrimary = false;

  std::set<int> visited{mother.get_track_id()};
  const auto* particle = &mother;
  while (particle->get_parent_id() != 0)
  {
    particle = truth.GetParticle(particle->get_parent_id());
    if (!particle || !visited.insert(particle->get_track_id()).second)
    {
      return nullptr;
    }
    m_g4Ancestors.push_back(particle->get_track_id());
    m_g4AncestorPdgs.push_back(particle->get_pid());
    if (m_g4XiPdg == 0 && isXi(particle->get_pid()))
    {
      m_g4XiPdg = particle->get_pid();
    }
  }
  m_g4ChainReachesPrimary = truth.is_primary(particle);
  return m_g4ChainReachesPrimary ? particle : nullptr;
}

// Use the nearest Xi in the generator graph. Conflicting Xi signs/species at the
// same depth are ambiguous. A missing starting vertex is also unknown.
LFJetMCTruthWriter::HepMCXi LFJetMCTruthWriter::findHepMCXi(const HepMC::GenParticle& anchor)
{
  const auto* firstVertex = anchor.production_vertex();
  if (!firstVertex || firstVertex->particles_in_size() == 0)
  {
    return {};
  }

  std::set<const HepMC::GenParticle*> visited{&anchor};
  std::vector<const HepMC::GenParticle*> layer{&anchor};
  while (!layer.empty())
  {
    std::set<int> xiPdgs;
    std::vector<const HepMC::GenParticle*> next;
    for (const auto* particle : layer)
    {
      const auto* vertex = particle->production_vertex();
      if (!vertex)
      {
        continue;
      }
      for (auto it = vertex->particles_in_const_begin(); it != vertex->particles_in_const_end(); ++it)
      {
        const auto* parent = *it;
        if (parent && visited.insert(parent).second)
        {
          if (isXi(parent->pdg_id()))
          {
            xiPdgs.insert(parent->pdg_id());
          }
          next.push_back(parent);
        }
      }
    }
    if (xiPdgs.size() > 1)
    {
      return {0, false, true};
    }
    if (!xiPdgs.empty())
    {
      return {*xiPdgs.begin(), true, false};
    }
    layer.swap(next);
  }
  return {0, true, false};
}

void LFJetMCTruthWriter::fillXiOrigin(const PHG4Particle* root, const PHHepMCGenEventMap* hepmc)
{
  m_hepmcAnchorId = 0;
  m_hepmcAnchorBarcode = 0;
  m_hepmcXiPdg = 0;
  m_hepmcAncestryKnown = false;
  m_xiPdg = m_g4XiPdg;
  m_xiOrigin = Unknown;

  HepMCXi ancestor;
  if (root && hepmc && m_embeddingKnown && root->get_barcode() > 0)
  {
    const auto* subevent = hepmc->get(m_embeddingId);
    const auto* event = subevent && subevent->get_embedding_id() == m_embeddingId
                            ? subevent->getEvent()
                            : nullptr;
    const auto* anchor = event ? event->barcode_to_particle(root->get_barcode()) : nullptr;
    if (anchor && anchor->pdg_id() == root->get_pid())
    {
      m_hepmcAnchorId = root->get_track_id();
      m_hepmcAnchorBarcode = root->get_barcode();
      ancestor = findHepMCXi(*anchor);
      m_hepmcXiPdg = ancestor.pdg;
      m_hepmcAncestryKnown = ancestor.known;
    }
  }

  // The verified HepMC segment extends the G4 chain upstream. A closer G4 Xi
  // has priority over any Xi further back in the generator record.
  if (m_xiPdg == 0 && ancestor.known)
  {
    m_xiPdg = ancestor.pdg;
    m_xiOrigin = NoXiInHepMC;
  }
  if (std::abs(m_xiPdg) == 3312)
  {
    m_xiOrigin = ChargedXi;
  }
  else if (std::abs(m_xiPdg) == 3322)
  {
    m_xiOrigin = NeutralXi;
  }
  else if (ancestor.ambiguous)
  {
    m_xiOrigin = AmbiguousHepMC;
  }
}
