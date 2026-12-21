#ifndef LFJETMCTRUTHWRITER_H
#define LFJETMCTRUTHWRITER_H

#include "LFJetMCEventKey.h"

#include <fun4all/SubsysReco.h>

#include <array>
#include <map>
#include <memory>
#include <string>
#include <vector>

class PHCompositeNode;
class PHG4Particle;
class PHG4TruthInfoContainer;
class PHHepMCGenEventMap;
class TFile;
class TTree;

namespace HepMC
{
class GenParticle;
}

class LFJetMCTruthWriter : public SubsysReco
{
 public:
  explicit LFJetMCTruthWriter(const std::string& outputFile);
  ~LFJetMCTruthWriter() override;

  void setDecayFinderNames(const std::string& kshortName, const std::string& lambdaName);
  void setDaughterPDGIDs(const std::array<int, 2>& kshort, const std::array<int, 2>& lambda);
  void DoTruthJet_radius(const std::vector<float>& radii);

  int Init(PHCompositeNode*) override;
  int process_event(PHCompositeNode* topNode) override;
  int End(PHCompositeNode*) override;

 private:
  using Daughters = std::vector<const PHG4Particle*>;

  enum XiOrigin
  {
    Unknown = 0,
    NoXiInHepMC = 1,
    ChargedXi = 2,
    NeutralXi = 3,
    AmbiguousHepMC = 4
  };

  struct HepMCXi
  {
    int pdg = 0;
    bool known = false;
    bool ambiguous = false;
  };

  static bool isV0(int pdg);
  static bool isXi(int pdg);
  bool fillDecayMap(PHCompositeNode* topNode, const std::string& finder);
  void fillTruthJets(PHCompositeNode* topNode);
  void fillEvent(const PHG4TruthInfoContainer& truth, const PHHepMCGenEventMap* hepmc);
  static bool isLastCopy(const HepMC::GenParticle& particle);
  void fillGenerated(const PHHepMCGenEventMap& hepmc);
  bool fillGeantTruth(const PHG4TruthInfoContainer& truth, const PHHepMCGenEventMap* hepmc);
  static std::array<double, 3> vertexPosition(const PHG4TruthInfoContainer& truth, int vertexId);
  void fillDaughters(const Daughters& daughters, const PHG4TruthInfoContainer& truth);
  const PHG4Particle* fillGeantAncestry(const PHG4TruthInfoContainer& truth,
                                      const PHG4Particle& mother);
  static HepMCXi findHepMCXi(const HepMC::GenParticle& anchor);
  void fillXiOrigin(const PHG4Particle* root, const PHHepMCGenEventMap* hepmc);

  std::string m_outputFile;
  LFJetMC::EventKey m_key;
  std::unique_ptr<TFile> m_file;
  TTree* m_jetTree = nullptr;
  TTree* m_v0Tree = nullptr;
  TTree* m_generatedTree = nullptr;
  TTree* m_decayTree = nullptr;
  std::string m_kshortFinderName;
  std::string m_lambdaFinderName;
  std::array<int, 2> m_kshortDaughterPDGs{211, -211};
  std::array<int, 2> m_lambdaDaughterPDGs{2212, -211};
  unsigned int m_decayKey = 0;
  std::vector<int> m_decaySourceIds, m_decayBarcodes, m_decayPdgs;

  double m_truthPvZ = 0;
  bool m_hasTruthPv = false;
  int m_hepmcSubevents = 0;

  struct TruthJetBranches
  {
    bool present = false;
    std::vector<unsigned int> id;
    std::vector<float> energy, pt, eta, phi;
  };
  std::vector<float> m_truthJetRadii{0.4f};
  std::map<std::string, TruthJetBranches> m_truthJets;

  int m_motherId = 0;
  int m_motherPdg = 0;
  int m_motherBarcode = 0;
  int m_primaryId = 0;
  int m_parentId = 0;
  int m_parentPdg = 0;
  bool m_parentFound = false;
  bool m_isPrimary = false;
  bool m_isSphenixPrimary = false;
  int m_embeddingId = 0;
  bool m_embeddingKnown = false;
  int m_productionVertex = 0;
  int m_decayVertex = 0;
  std::array<double, 3> m_productionPosition{}, m_decayPosition{};
  double m_motherPx = 0;
  double m_motherPy = 0;
  double m_motherPz = 0;
  double m_motherEnergy = 0;
  std::vector<int> m_daughterIds, m_daughterPdgs, m_daughterVertices;
  std::vector<float> m_daughterPx, m_daughterPy, m_daughterPz, m_daughterEnergy;
  std::vector<int>* m_selectedDaughterIds = nullptr;  // Owned by the transient event node.
  bool m_targetDecay = false;
  std::vector<int> m_g4Ancestors, m_g4AncestorPdgs;
  bool m_g4ChainReachesPrimary = false;
  int m_g4XiPdg = 0;
  int m_hepmcAnchorId = 0;
  int m_hepmcAnchorBarcode = 0;
  int m_hepmcXiPdg = 0;
  bool m_hepmcAncestryKnown = false;
  int m_xiPdg = 0;
  int m_xiOrigin = Unknown;

  int m_genEmbeddingId = 0;
  int m_genBarcode = 0;
  int m_genPdg = 0;
  int m_genStatus = 0;
  bool m_genHasDecayVertex = false;
  double m_genPx = 0;
  double m_genPy = 0;
  double m_genPz = 0;
  double m_genEnergy = 0;
};

#endif
