#include "LFJetGlobalVertexReco.h"

#include <fun4all/Fun4AllReturnCodes.h>
#include <globalvertex/GlobalVertexMap.h>
#include <globalvertex/MbdVertexMap.h>
#include <globalvertex/SvtxVertexMap.h>
#include <phool/PHCompositeNode.h>
#include <phool/PHDataNode.h>
#include <phool/getClass.h>

#include <iostream>

namespace
{
  // The temporary view owns its nodes, while the DST owns the three maps.
  template <class Map>
  class BorrowedMap final : public PHDataNode<Map>
  {
   public:
    BorrowedMap(Map* map, const std::string& nodeName)
      : PHDataNode<Map>(map, nodeName) {}
    ~BorrowedMap() override { this->setData(nullptr); }
  };
}

LFJetGlobalVertexReco::LFJetGlobalVertexReco()
  : GlobalVertexReco("LFJetGlobalVertexReco")
{
}

int LFJetGlobalVertexReco::process_event(PHCompositeNode* topNode)
{
  auto* mbd = findNode::getClass<MbdVertexMap>(topNode, "MbdVertexMap");
  auto* svtx = findNode::getClass<SvtxVertexMap>(topNode, "SvtxVertexMap");
  auto* output = findNode::getClass<GlobalVertexMap>(topNode, "GlobalVertexMap");
  if (!mbd || !svtx || !output)
  {
    std::cerr << Name() << " missing MBD, SVTX or global vertex node\n";
    return Fun4AllReturnCodes::ABORTRUN;
  }
  if (!output->empty())
  {
    std::cerr << Name() << " GlobalVertexMap already filled. Register only one upstream producer.\n";
    return Fun4AllReturnCodes::ABORTRUN;
  }
  // Exclude SvtxTrackMap to keep GlobalVertexReco from rewriting track IDs.
  // Use the default vertex types: SVTX_MBD alone would drop SVTX-only events.
  PHCompositeNode view("LFJetVertexInputs");
  view.addNode(new BorrowedMap<MbdVertexMap>(mbd, "MbdVertexMap"));
  view.addNode(new BorrowedMap<SvtxVertexMap>(svtx, "SvtxVertexMap"));
  view.addNode(new BorrowedMap<GlobalVertexMap>(output, "GlobalVertexMap"));
  const int status = GlobalVertexReco::process_event(&view);
  if (status != Fun4AllReturnCodes::EVENT_OK) return status;

#if __has_include(<globalvertex/GlobalVertexv4.h>)
  // new.12 also creates a synthetic ZERO entry. Do not let it mask an
  // empty reconstruction. A measured SVTX or MBD at z=0 remains valid.
  for (const auto* vertex : output->get_gvtxs_with_type({GlobalVertex::ZERO}))
  {
    output->erase(vertex->get_id());
  }
#endif
  return Fun4AllReturnCodes::EVENT_OK;
}
