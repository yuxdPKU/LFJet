#include "LFJetMCEventKey.h"

#include <ffaobjects/EventHeader.h>
#include <fun4all/Fun4AllInputManager.h>
#include <fun4all/Fun4AllServer.h>
#include <fun4all/Fun4AllUtils.h>
#include <phool/getClass.h>

#include <TTree.h>

#include <filesystem>

namespace LFJetMC
{
bool EventKey::read(PHCompositeNode* topNode)
{
  const auto* header = findNode::getClass<EventHeader>(topNode, "EventHeader");
  auto* input = Fun4AllServer::instance()->getInputManager("G4Hits");
  if (!header || !input)
  {
    return false;
  }

  const auto& fileName = input->FileName();
  if (fileName.empty())
  {
    return false;
  }

  if (fileName != m_currentFile)
  {
    const auto runSegment = Fun4AllUtils::GetRunSegment(
        std::filesystem::path(fileName).filename().string());
    m_currentFile = fileName;
    m_fileRun = runSegment.first;
    segment = runSegment.second;
  }

  run = header->get_RunNumber();
  event = header->get_EvtSequence();
  return run > 0 && run == m_fileRun && segment >= 0 && event >= 0;
}

void EventKey::branch(TTree* tree)
{
  tree->Branch("run", &run);
  tree->Branch("segment", &segment);
  tree->Branch("event", &event);
}
}
