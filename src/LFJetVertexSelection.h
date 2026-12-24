#ifndef LFJET_LFJETVERTEXSELECTION_H
#define LFJET_LFJETVERTEXSELECTION_H

#include <fun4all/SubsysReco.h>

#include <cstddef>
#include <limits>
#include <memory>
#include <string>

class PHCompositeNode;

// Requires an upstream GlobalVertexMap before TowerJetInput and KFParticle.
// Resolve the official SVTX-MBD association before publishing the selected PV.
// Default selection is independent of MBD, including ties.
class LFJetVertexSelection : public SubsysReco
{
 public:
  enum class Mode
  {
    HighestOccupancy,         // Choose first, then veto on |delta z|.
    ClosestToMBD,
    HighestOccupancyNearMBD,  // Restrict to the matching window before ranking.
    SvtxOnly  // filter crossing and strict z first, rank by multiplicity then key
  };

  struct Result
  {
    bool passed = false;
    unsigned int mbdKey = std::numeric_limits<unsigned int>::max();
    bool hasMbdMatch = false;
    unsigned int matchedMbdKey = std::numeric_limits<unsigned int>::max();
    double matchedMbdZ = std::numeric_limits<double>::quiet_NaN();
    unsigned int svtxKey = std::numeric_limits<unsigned int>::max();
    double mbdZ = std::numeric_limits<double>::quiet_NaN();
    double svtxZ = std::numeric_limits<double>::quiet_NaN();
    double deltaZ = std::numeric_limits<double>::quiet_NaN();  // SVTX - MBD, cm
    std::size_t nMbd = 0;       // finite MBD z values before the z cut, independent of crossing
    std::size_t nEligible = 0;  // SVTX after crossing and z, before distance cut
    std::size_t nTracks = 0;    // raw SvtxVertex::size_tracks()
  };

  explicit LFJetVertexSelection(const std::string& name = "LFJetVertexSelection");
  ~LFJetVertexSelection() override;

  // Crossing applies only to SVTX. Distances in cm. SvtxOnly uses a strict upper bound.
  void setVertexCuts(int crossing, double maxAbsZ)
  {
    setVertexCuts(crossing, maxAbsZ, maxAbsZ);
  }
  void setVertexCuts(int crossing, double maxAbsMbdZ, double maxAbsSvtxZ);
  void setMaxAbsDeltaZ(double cm);
  void setMode(Mode mode) { m_mode = mode; }
  // Set before registration. An empty path disables vertex QA (default).
  void setQAOutput(const std::string& path) { m_qaPath = path; }
  // For two jet branches, keep MBD-only and SVTX-only entries in the same map.
  void setSeparateMBD(bool enable) { m_separateMBD = enable; }
  const Result& result() const { return m_result; }

  int Init(PHCompositeNode* topNode) override;
  int InitRun(PHCompositeNode* topNode) override;
  int process_event(PHCompositeNode* topNode) override;
  int End(PHCompositeNode* topNode) override;

 private:
  int selectVertex(PHCompositeNode* topNode);
  struct QA;
  std::string m_qaPath;
  std::unique_ptr<QA> m_qa;
  int m_svtxCrossing = 0;
  double m_maxAbsMbdZ = 10.;
  double m_maxAbsSvtxZ = 10.;
  double m_maxAbsDeltaZ = 6.;
  Mode m_mode = Mode::SvtxOnly;
  bool m_separateMBD = false;
  Result m_result;
};

#endif
