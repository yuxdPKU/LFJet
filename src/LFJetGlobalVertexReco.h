#ifndef LFJET_LFJETGLOBALVERTEXRECO_H
#define LFJET_LFJETGLOBALVERTEXRECO_H

#include <globalvertex/GlobalVertexReco.h>

// Upstream producer for the LFJet macros. The inherited InitRun creates the
// standard node. Run the full vertex association, including unmatched vertices.
class LFJetGlobalVertexReco final : public GlobalVertexReco
{
 public:
  LFJetGlobalVertexReco();
  int process_event(PHCompositeNode* topNode) override;
};

#endif
