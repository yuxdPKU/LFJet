#include "LFJetMCTrackMatchWriter.h"

#include <fun4all/Fun4AllReturnCodes.h>
#include <phool/getClass.h>
#include <trackbase/TrkrDefs.h>
#include <trackbase_historic/PHG4ParticleSvtxMap.h>
#include <trackbase_historic/SvtxTrack.h>
#include <trackbase_historic/SvtxTrackMap.h>
#include <trackbase_historic/TrackSeed.h>

#include <TDirectory.h>
#include <TFile.h>
#include <TTree.h>

#include <iostream>
#include <limits>
#include <vector>

LFJetMCTrackMatchWriter::LFJetMCTrackMatchWriter(const std::string& outputFile)
  : SubsysReco("LFJetMCTrackMatchWriter")
  , m_outputFile(outputFile)
{
}

LFJetMCTrackMatchWriter::~LFJetMCTrackMatchWriter() = default;

int LFJetMCTrackMatchWriter::Init(PHCompositeNode*)
{
  TDirectory::TContext context;
  m_file.reset(TFile::Open(m_outputFile.c_str(), "RECREATE"));
  if (!m_file || m_file->IsZombie() || !m_file->IsWritable())
  {
    std::cerr << Name() << ": unable to create " << m_outputFile << std::endl;
    return Fun4AllReturnCodes::ABORTRUN;
  }
  m_file->cd();

  m_links = new TTree("TrackTruthMatches", "Truth-to-reco matches for selected V0 daughters");
  m_key.branch(m_links);
  m_links->Branch("reco_track_id", &m_recoTrackId, "reco_track_id/i");
  m_links->Branch("truth_track_id", &m_truthTrackId, "truth_track_id/I");
  m_links->Branch("match_weight", &m_matchWeight, "match_weight/F");
  m_links->Branch("has_reco_match", &m_hasRecoMatch, "has_reco_match/O");
  m_links->Branch("bunch_crossing", &m_bunchCrossing, "bunch_crossing/S");
  m_links->Branch("bunch_crossing_valid", &m_bunchCrossingValid, "bunch_crossing_valid/O");
  m_links->Branch("nMVTX", &m_nMvtx, "nMVTX/i");
  m_links->Branch("nINTT", &m_nIntt, "nINTT/i");

  return Fun4AllReturnCodes::EVENT_OK;
}

int LFJetMCTrackMatchWriter::process_event(PHCompositeNode* topNode)
{
  const auto* daughterIds = findNode::getClass<std::vector<int>>(topNode, "LFJetMCTruthDaughterIDs");
  const auto* tracks = findNode::getClass<SvtxTrackMap>(topNode, "SvtxTrackMap");
  const auto* truthLinks = findNode::getClass<PHG4ParticleSvtxMap>(topNode, "PHG4ParticleSvtxMap");
  if (!daughterIds || !tracks || !truthLinks || !truthLinks->processed())
  {
    std::cerr << Name() << ": missing daughter IDs, SvtxTrackMap or processed PHG4ParticleSvtxMap" << std::endl;
    return Fun4AllReturnCodes::ABORTRUN;
  }
  if (!m_key.read(topNode))
  {
    return Fun4AllReturnCodes::ABORTRUN;
  }

  const auto linkEnd = truthLinks->end();
  for (const int daughterId : *daughterIds)
  {
    m_truthTrackId = daughterId;
    bool found = false;
    const auto entry = truthLinks->find(daughterId);
    if (entry != linkEnd)
    {
      for (const auto& [weight, recoIds] : entry->second)
      {
        for (const unsigned int recoId : recoIds)
        {
          const auto* track = tracks->get(recoId);
          if (!track)
          {
            std::cerr << Name() << ": truth map references missing reco track " << recoId << std::endl;
            return Fun4AllReturnCodes::ABORTRUN;
          }
          if (!fillMatch(track, weight))
          {
            return Fun4AllReturnCodes::ABORTRUN;
          }
          found = true;
        }
      }
    }
    // Keep one explicit row for a queried daughter with no entry in the truth-to-reco map.
    if (!found && !fillMatch(nullptr, 0.f))
    {
      return Fun4AllReturnCodes::ABORTRUN;
    }
  }

  return Fun4AllReturnCodes::EVENT_OK;
}

bool LFJetMCTrackMatchWriter::fillMatch(const SvtxTrack* track, float weight)
{
  m_hasRecoMatch = track != nullptr;
  m_recoTrackId = track ? track->get_id() : std::numeric_limits<unsigned int>::max();
  m_matchWeight = weight;
  m_bunchCrossing = track ? track->get_crossing() : std::numeric_limits<short>::max();
  m_bunchCrossingValid = m_bunchCrossing != std::numeric_limits<short>::max();
  m_nMvtx = 0;
  m_nIntt = 0;
  const auto* seed = track ? track->get_silicon_seed() : nullptr;
  if (seed)
  {
    for (auto key = seed->begin_cluster_keys(); key != seed->end_cluster_keys(); ++key)
    {
      const auto detector = TrkrDefs::getTrkrId(*key);
      if (detector == TrkrDefs::mvtxId)
      {
        ++m_nMvtx;
      }
      else if (detector == TrkrDefs::inttId)
      {
        ++m_nIntt;
      }
    }
  }
  if (m_links->Fill() < 0)
  {
    std::cerr << Name() << ": unable to write a truth-link row" << std::endl;
    return false;
  }
  return true;
}

int LFJetMCTrackMatchWriter::End(PHCompositeNode*)
{
  if (!m_file || !m_file->IsOpen())
  {
    return Fun4AllReturnCodes::EVENT_OK;
  }
  int written = 0;
  {
    TDirectory::TContext context(m_file.get());
    written = m_file->Write();
  }
  m_file->Close();
  if (written <= 0)
  {
    std::cerr << Name() << ": unable to write " << m_outputFile << std::endl;
    return Fun4AllReturnCodes::ABORTRUN;
  }
  return Fun4AllReturnCodes::EVENT_OK;
}
