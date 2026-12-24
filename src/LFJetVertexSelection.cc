#include "LFJetVertexSelection.h"

#include <ffaobjects/EventHeader.h>
#include <fun4all/Fun4AllReturnCodes.h>
#include <globalvertex/GlobalVertexMapv1.h>
#if __has_include(<globalvertex/GlobalVertexv4.h>)
#include <globalvertex/GlobalVertexv4.h>
using OutputVertex = GlobalVertexv4;
#else
#include <globalvertex/GlobalVertexv3.h>
using OutputVertex = GlobalVertexv3;
#endif
#include <globalvertex/MbdVertex.h>
#include <globalvertex/MbdVertexMap.h>
#include <globalvertex/SvtxVertex.h>
#include <globalvertex/SvtxVertexMap.h>
#include <phool/PHCompositeNode.h>
#include <phool/getClass.h>

#include <TDirectory.h>
#include <TFile.h>
#include <TTree.h>

#include <cmath>
#include <iostream>
#include <memory>
#include <stdexcept>
#include <vector>

namespace
{
  using Fun4AllReturnCodes::ABORTEVENT;
  using Fun4AllReturnCodes::ABORTRUN;
  using Fun4AllReturnCodes::EVENT_OK;

  const Vertex* matchedMbd(const GlobalVertexMap& vertices, unsigned int svtxId)
  {
    for (const auto& entry : vertices)
    {
      const auto* global = entry.second;
      if (!global) continue;
      const auto sv = global->find_vertexes(GlobalVertex::SVTX);
      const auto mb = global->find_vertexes(GlobalVertex::MBD);
      if (sv == global->end_vertexes() || mb == global->end_vertexes()) continue;
      for (const auto* member : sv->second)
      {
        if (!member || member->get_id() != svtxId) continue;
        for (const auto* partner : mb->second)
        {
          if (partner) return partner;
        }
      }
    }
    return nullptr;
  }

  void checkLimit(double value)
  {
    if (!std::isfinite(value) || value < 0.)
    {
      throw std::invalid_argument("LFJet vertex limits must be finite and nonnegative");
    }
  }

  bool attach(OutputVertex& global, GlobalVertex::VTXTYPE type, const Vertex& vertex)
  {
    // The global object owns its members. Never transfer a DST-owned pointer.
    global.clone_insert_vtx(type, &vertex);
    const auto member = global.find_vertexes(type);
    return member != global.end_vertexes() && member->second.size() == 1 &&
           member->second.front() && member->second.front()->get_id() == vertex.get_id();
  }
}

// Allocated only when a QA file is requested. Keep the original map order and
// all candidates so that alternative rankings and z windows can be replayed.
struct LFJetVertexSelection::QA
{
  int run = -1, event = -1;
  int mode = 0;
  std::vector<unsigned int> mbdKeys, svtxKeys, svtxNTracks;
  std::vector<short> mbdCrossings, svtxCrossings;
  std::vector<float> mbdX, mbdY, mbdZ, mbdZErr, mbdT, mbdTErr;
  std::vector<float> svtxX, svtxY, svtxZ, svtxChi2;
  std::vector<unsigned int> mbdId, svtxId, svtxNdof, trackIds, offsets;
  std::vector<int> mbdNTracks;  // -1: MBD has no tracking association
  bool hasMbdMap = false;
  std::unique_ptr<TFile> file;
  TTree* tree = nullptr;  // owned by file
};

LFJetVertexSelection::LFJetVertexSelection(const std::string& name)
  : SubsysReco(name)
{
}

LFJetVertexSelection::~LFJetVertexSelection() = default;

int LFJetVertexSelection::Init(PHCompositeNode*)
{
  if (m_qaPath.empty()) return EVENT_OK;
  TDirectory::TContext context;
  m_qa = std::make_unique<QA>();
  auto& q = *m_qa;
  q.file.reset(TFile::Open(m_qaPath.c_str(), "RECREATE"));
  if (!q.file || q.file->IsZombie() || !q.file->IsWritable())
  {
    std::cerr << Name() << " cannot write vertex QA to " << m_qaPath << '\n';
    return ABORTRUN;
  }
  q.tree = new TTree("VertexQA", "LFJet vertex selection before the event veto");
  q.tree->SetDirectory(q.file.get());
  q.tree->Branch("run", &q.run);
  q.tree->Branch("event", &q.event);
  q.tree->Branch("mode", &q.mode);
  q.tree->Branch("crossing", &m_svtxCrossing);
  q.tree->Branch("max_abs_mbd_z", &m_maxAbsMbdZ);
  q.tree->Branch("max_abs_svtx_z", &m_maxAbsSvtxZ);
  q.tree->Branch("max_abs_delta_z", &m_maxAbsDeltaZ);
  q.tree->Branch("mbd_x", &q.mbdX);
  q.tree->Branch("mbd_y", &q.mbdY);
  q.tree->Branch("mbd_id", &q.mbdId);
  q.tree->Branch("mbd_z_err", &q.mbdZErr);
  q.tree->Branch("mbd_t", &q.mbdT);
  q.tree->Branch("mbd_t_err", &q.mbdTErr);
  q.tree->Branch("mbd_ntracks", &q.mbdNTracks);
  q.tree->Branch("svtx_x", &q.svtxX);
  q.tree->Branch("svtx_y", &q.svtxY);
  q.tree->Branch("svtx_id", &q.svtxId);
  q.tree->Branch("svtx_chi2", &q.svtxChi2);
  q.tree->Branch("svtx_ndof", &q.svtxNdof);
  q.tree->Branch("svtx_track_ids", &q.trackIds);
  q.tree->Branch("svtx_track_offsets", &q.offsets);
  q.tree->Branch("has_mbd_map", &q.hasMbdMap);
  q.tree->Branch("n_eligible", &m_result.nEligible);
  q.tree->Branch("selected_svtx_ntracks", &m_result.nTracks);
  q.tree->Branch("mbd_key", &q.mbdKeys);
  q.tree->Branch("mbd_z", &q.mbdZ);
  q.tree->Branch("mbd_crossing", &q.mbdCrossings);
  q.tree->Branch("svtx_key", &q.svtxKeys);
  q.tree->Branch("svtx_z", &q.svtxZ);
  q.tree->Branch("svtx_crossing", &q.svtxCrossings);
  q.tree->Branch("svtx_ntracks", &q.svtxNTracks);
  q.tree->Branch("selected_mbd_key", &m_result.mbdKey);
  q.tree->Branch("selected_svtx_key", &m_result.svtxKey);
  q.tree->Branch("has_mbd_match", &m_result.hasMbdMatch);
  q.tree->Branch("matched_mbd_key", &m_result.matchedMbdKey);
  q.tree->Branch("matched_mbd_z", &m_result.matchedMbdZ);
  q.tree->Branch("selected_mbd_z", &m_result.mbdZ);
  q.tree->Branch("selected_svtx_z", &m_result.svtxZ);
  q.tree->Branch("delta_z", &m_result.deltaZ);
  q.tree->Branch("passed", &m_result.passed);
  return EVENT_OK;
}

int LFJetVertexSelection::End(PHCompositeNode*)
{
  if (!m_qa || !m_qa->tree) return EVENT_OK;
  TDirectory::TContext context;
  m_qa->file->cd();
  const int written = m_qa->tree->Write();
  m_qa->file->Close();
  const bool failed = written <= 0 || m_qa->file->TestBit(TFile::kWriteError);
  m_qa.reset();
  return failed ? ABORTRUN : EVENT_OK;
}

void LFJetVertexSelection::setVertexCuts(int crossing, double maxAbsMbdZ, double maxAbsSvtxZ)
{
  if (crossing < std::numeric_limits<short>::min() || crossing >= std::numeric_limits<short>::max())
  {
    throw std::invalid_argument("Invalid or unset vertex crossing");
  }
  checkLimit(maxAbsMbdZ);
  checkLimit(maxAbsSvtxZ);
  m_svtxCrossing = crossing;
  m_maxAbsMbdZ = maxAbsMbdZ;
  m_maxAbsSvtxZ = maxAbsSvtxZ;
}

void LFJetVertexSelection::setMaxAbsDeltaZ(double cm)
{
  checkLimit(cm);
  m_maxAbsDeltaZ = cm;
}

int LFJetVertexSelection::InitRun(PHCompositeNode* topNode)
{
  // InitRun precedes event filling. Check the node here and its contents per event.
  if (!findNode::getClass<GlobalVertexMapv1>(topNode, "GlobalVertexMap"))
  {
    std::cerr << Name() << " ERROR: missing GlobalVertexMapv1. Register a vertex producer first.\n";
    return ABORTRUN;
  }
  return EVENT_OK;
}

int LFJetVertexSelection::process_event(PHCompositeNode* topNode)
{
  const int status = selectVertex(topNode);
  if (!m_qa || status == ABORTRUN) return status;

  auto& q = *m_qa;
  const auto* header = findNode::getClass<EventHeader>(topNode, "EventHeader");
  q.run = header ? header->get_RunNumber() : -1;
  q.event = header ? header->get_EvtSequence() : -1;
  q.mode = static_cast<int>(m_mode);
  q.mbdX.clear();
  q.mbdY.clear();
  q.mbdId.clear();
  q.mbdZErr.clear();
  q.mbdT.clear();
  q.mbdTErr.clear();
  q.mbdNTracks.clear();
  q.svtxX.clear();
  q.svtxY.clear();
  q.svtxId.clear();
  q.svtxChi2.clear();
  q.svtxNdof.clear();
  q.trackIds.clear();
  q.offsets.clear();
  q.offsets.push_back(0);
  q.mbdKeys.clear();
  q.mbdZ.clear();
  q.mbdCrossings.clear();
  q.svtxKeys.clear();
  q.svtxZ.clear();
  q.svtxCrossings.clear();
  q.svtxNTracks.clear();
  const auto* mbd = findNode::getClass<MbdVertexMap>(topNode, "MbdVertexMap");
  q.hasMbdMap = mbd != nullptr;
  if (mbd) for (const auto& [key, v] : *mbd)
  {
    if (!v) continue;
    q.mbdKeys.push_back(key);
    q.mbdId.push_back(v->get_id());
    q.mbdX.push_back(v->get_x());
    q.mbdY.push_back(v->get_y());
    q.mbdZErr.push_back(v->get_z_err());
    q.mbdT.push_back(v->get_t());
    q.mbdTErr.push_back(v->get_t_err());
    q.mbdNTracks.push_back(-1);
    q.mbdZ.push_back(v->get_z());
    q.mbdCrossings.push_back(v->get_beam_crossing());
  }
  for (const auto& [key, v] : *findNode::getClass<SvtxVertexMap>(topNode, "SvtxVertexMap"))
  {
    if (!v) continue;
    q.svtxKeys.push_back(key);
    q.svtxId.push_back(v->get_id());
    q.svtxX.push_back(v->get_x());
    q.svtxY.push_back(v->get_y());
    q.svtxChi2.push_back(v->get_chisq());
    q.svtxNdof.push_back(v->get_ndof());
    q.trackIds.insert(q.trackIds.end(), v->begin_tracks(), v->end_tracks());
    q.offsets.push_back(q.trackIds.size());
    q.svtxZ.push_back(v->get_z());
    q.svtxCrossings.push_back(v->get_beam_crossing());
    q.svtxNTracks.push_back(v->size_tracks());
  }
  if (q.tree->Fill() < 0) return ABORTRUN;
  return status;
}

int LFJetVertexSelection::selectVertex(PHCompositeNode* topNode)
{
  m_result = {};
  auto* mbd = findNode::getClass<MbdVertexMap>(topNode, "MbdVertexMap");
  auto* svtx = findNode::getClass<SvtxVertexMap>(topNode, "SvtxVertexMap");
  auto* output = findNode::getClass<GlobalVertexMapv1>(topNode, "GlobalVertexMap");
  if (!svtx || !output)
  {
    std::cerr << Name() << " requires SvtxVertexMap and GlobalVertexMapv1\n";
    return ABORTRUN;
  }
  const bool svtxOnly = m_mode == Mode::SvtxOnly;
  const MbdVertex* reference = nullptr;
  if (mbd) for (const auto& [key, v] : *mbd)
  {
    if (!v || !std::isfinite(v->get_z())) continue;
    ++m_result.nMbd;
    // Match the first finite MBD reference in map order, then cut on z.
    if (!reference)
    {
      reference = v;
      m_result.mbdKey = key;
      m_result.mbdZ = v->get_z();
    }
  }
  if (!svtxOnly && (!reference || std::abs(m_result.mbdZ) > m_maxAbsMbdZ)) return ABORTEVENT;

  const SvtxVertex* best = nullptr;
  for (const auto& [key, v] : *svtx)
  {
    if (!v || v->get_beam_crossing() != m_svtxCrossing) continue;
    const double z = v->get_z();
    if (!std::isfinite(z) || (svtxOnly ? std::abs(z) >= m_maxAbsSvtxZ : std::abs(z) > m_maxAbsSvtxZ)) continue;
    ++m_result.nEligible;
    const double dz = z - m_result.mbdZ;
    const double distance = std::abs(dz);
    if (m_mode == Mode::HighestOccupancyNearMBD && distance > m_maxAbsDeltaZ) continue;

    const auto n = v->size_tracks();
    if (best && svtxOnly)
    {
      if (n < m_result.nTracks || (n == m_result.nTracks && key >= m_result.svtxKey)) continue;
    }
    else if (best)
    {
      // Ties use the other observable, then the original map key.
      const double previous = std::abs(m_result.deltaZ);
      if (m_mode == Mode::ClosestToMBD && distance != previous)
      {
        if (distance > previous) continue;
      }
      else if (n != m_result.nTracks)
      {
        if (n < m_result.nTracks) continue;
      }
      else if (distance > previous || (distance == previous && key >= m_result.svtxKey))
      {
        continue;
      }
    }
    best = v;
    m_result.svtxKey = key;
    m_result.svtxZ = z;
    m_result.deltaZ = dz;
    m_result.nTracks = n;
  }

  // A failed winner vetoes the event, without trying a lower-ranked vertex.
  if (!best || (!svtxOnly && (!m_result.nTracks || std::abs(m_result.deltaZ) > m_maxAbsDeltaZ))) return ABORTEVENT;
  if (best->get_id() != m_result.svtxKey)
  {
    std::cerr << Name() << " SVTX ID does not resolve to the selected DST key\n";
    return ABORTRUN;
  }

  const auto* partner = matchedMbd(*output, best->get_id());
  if (partner)
  {
    m_result.hasMbdMatch = true;
    m_result.matchedMbdKey = partner->get_id();
    m_result.matchedMbdZ = partner->get_z();
  }

  // Global id 0 is independent of the original SVTX id that KFParticle resolves.
  auto pv = std::make_unique<OutputVertex>();
  pv->set_id(0);
  pv->set_beam_crossing(best->get_beam_crossing());
  if (!attach(*pv, GlobalVertex::SVTX, *best)) return ABORTRUN;
  std::unique_ptr<OutputVertex> separate;
  if (m_separateMBD && reference)
  {
    separate = std::make_unique<OutputVertex>();
    separate->set_id(1);
    separate->set_beam_crossing(reference->get_beam_crossing());
    if (!attach(*separate, GlobalVertex::MBD, *reference)) return ABORTRUN;
  }
  else if (partner && !attach(*pv, GlobalVertex::MBD, *partner))
  {
    return ABORTRUN;
  }
  // GlobalVertexv4 cannot resolve a zero-track SVTX. Never substitute MBD z.
  if (!m_result.nTracks && (partner || pv->get_z() != m_result.svtxZ)) return ABORTEVENT;
  if (pv->get_z() != m_result.svtxZ || (separate && separate->get_z() != m_result.mbdZ))
  {
    std::cerr << Name() << " failed to preserve the selected vertex coordinates\n";
    return ABORTRUN;
  }
  // The partner belongs to the input GlobalVertex. Both deep copies are
  // complete before Reset deletes the old objects. Never re-rank on a miss.
  output->Reset();
  output->insert(pv.release());
  if (separate) output->insert(separate.release());
  m_result.passed = true;
  return EVENT_OK;
}
