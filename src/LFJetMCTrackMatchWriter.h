#ifndef LFJETMCTRACKMATCHWRITER_H
#define LFJETMCTRACKMATCHWRITER_H

#include "LFJetMCEventKey.h"

#include <fun4all/SubsysReco.h>

#include <memory>
#include <string>

class PHCompositeNode;
class SvtxTrack;
class TFile;
class TTree;

class LFJetMCTrackMatchWriter : public SubsysReco
{
 public:
  explicit LFJetMCTrackMatchWriter(const std::string& outputFile);
  ~LFJetMCTrackMatchWriter() override;

  int Init(PHCompositeNode*) override;
  int process_event(PHCompositeNode* topNode) override;
  int End(PHCompositeNode*) override;

 private:
  bool fillMatch(const SvtxTrack* track, float weight);

  std::string m_outputFile;
  LFJetMC::EventKey m_key;
  std::unique_ptr<TFile> m_file;
  TTree* m_links = nullptr;

  unsigned int m_recoTrackId = 0;
  int m_truthTrackId = 0;
  float m_matchWeight = 0;
  bool m_hasRecoMatch = false;
  short m_bunchCrossing = 0;
  bool m_bunchCrossingValid = false;
  unsigned int m_nMvtx = 0;
  unsigned int m_nIntt = 0;
};

#endif
