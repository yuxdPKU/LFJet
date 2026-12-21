#pragma once
#include "../mc/match_io.h"
#include "../geometric_acceptance/acceptance.h"
#include "../feed_down/origin.h"
#include "../selection_efficiency/selection.h"
#include <limits>

namespace lfmc
{
using Ref = std::optional<lambda_ks_jet::Jet>;
enum Cone : int { Outside=0, JC=1, PCplus=2, PCminus=3 };

inline Ref reference(const std::vector<JetInput> &input)
{
  using namespace lambda_ks_jet;
  std::vector<Jet> eligible;
  for (const auto &j : input)
  {
    const Jet jet{j.pt,j.eta,j.phi};
    if (eligible_jet(j.e,jet)) eligible.push_back(jet);
  }
  return pc_reference_jet(eligible,0.4,0.4);
}

inline int cone(const Ref &ref,double eta,double phi,float &dr)
{
  using namespace lambda_ks_jet;
  dr=NAN;
  if (!ref || !(std::abs(eta)<v0_eta_acceptance) || !std::isfinite(phi)) return Outside;
  const auto pair=jet_pair(eta,phi,*ref);
  dr=pair.dr; // Delta R to the jet axis, including for a PC association.
  switch (jet_region(pair,0.4))
  {
    case JetRegion::InJet: return JC;
    case JetRegion::OutOfJet: return pair.dphi>0 ? PCplus : PCminus;
    default: return Outside;
  }
}

struct MatchedEvent
{
  MatchEvent event;
  std::vector<MatchedV0> mothers;
  std::vector<MatchedOS> candidates;
};

inline bool truth_fiducial(double eta,double production_z)
{
  return in_vertex_window(production_z) && std::abs(eta)<lambda_ks_jet::v0_eta_acceptance;
}

inline bool inclusive(double pt,double eta)
{
  return std::abs(eta)<lambda_ks_jet::v0_eta_acceptance && lambda_ks_jet::v0_pt_bin(pt)>=0;
}

// Record directions and links before truth slicing. Reweighting the samples
// later therefore does not require reopening the original jet/track trees.
inline MatchedEvent match_event(const Event &ev,int segment,double threshold)
{
  MatchedEvent result;
  auto &out=result.event;
  out.segment=segment;
  out.event=ev.event;
  out.has_reco_jets=ev.has_reco_jets;
  out.qa=ev.truth_qa;
  for (const auto &j:ev.truth_jets)
  {
    if (!std::isfinite(j.pt) || j.pt<0) throw std::runtime_error("Bad truth jet pT");
    out.lead_truth_pt=std::max(out.lead_truth_pt,double(j.pt));
  }
  for (const auto &j:ev.reco_jets) out.max_raw_pt=std::max(out.max_raw_pt,double(j.raw_pt));
  const auto truth=reference(ev.truth_jets), reco=reference(ev.reco_jets);
  out.truth_ref=bool(truth);
  out.reco_ref=bool(reco);
  if (truth)
  {
    out.truth_jet_pt=truth->pt;
    out.truth_jet_eta=truth->eta;
    out.truth_jet_phi=truth->phi;
    ++out.qa["truth_ref"];
  }
  if (reco)
  {
    out.reco_jet_pt=reco->pt;
    out.reco_jet_eta=reco->eta;
    out.reco_jet_phi=reco->phi;
    ++out.qa["reco_ref"];
  }
  if (truth && reco)
  {
    ++out.qa["both_refs"];
    if (lambda_ks_jet::jet_pair(reco->eta,reco->phi,*truth).dr>=0.2) ++out.qa["ref_dr_ge_0.2"];
  }
  if (!ev.has_reco_jets) ++out.qa["no_reco_entry"];

  // Keep all in-cone OS hypotheses for data-like mass fits, including fakes.
  for (const auto &c:ev.candidates)
  {
    ++out.qa["OS"];
    const bool selected=mass_bin(c)>=0;
    if (!in_vertex_window(c.primary_vertex_z)) ++out.qa["OS_outside_reco_z"];
    if (selected) ++out.qa["selected_OS"];
    float dr;
    const int r=cone(reco,c.eta,c.phi,dr);
    if (r!=Outside) result.candidates.push_back({c.pdg,{c.id[0],c.id[1]},selected,c.pt,c.eta,c.phi,c.mass,r,dr,c.primary_vertex_z});
  }

  const auto selected=select(ev,threshold);
  out.alternatives=selected.alternatives;
  if (out.alternatives) out.qa["clone_or_shared_track"]+=out.alternatives;
  for (std::size_t i=0;i<ev.mothers.size();++i)
  {
    const Mother &m=ev.mothers[i];
    const auto &tracks=selected.tracks[i];
    const auto *c=selected.selected[i];
    const auto name=species(m.pdg), source=origin(m);
    ++out.qa["truth_"+name];
    ++out.qa["origin_"+source];
    if (source=="XiCharged" || source=="XiNeutral")
      ++out.qa[name+"_"+source+(m.id==m.primary_id ? "_generator" : "_G4")];
    if (!tracks.covered) ++out.qa["missing_track_rows"];
    if (!tracks.pairs.empty()) ++out.qa["matched_pair"];
    if (c) ++out.qa["KFP_matched"];

    MatchedV0 v;
    const double eta=pseudorapidity(m.px,m.py,m.pz);
    v.truth_production_z=m.production_z;
    v.reco_pv_z=c?c->primary_vertex_z:missing_z;
    const bool truth_ok=truth_fiducial(eta,m.production_z);
    if (!in_vertex_window(m.production_z)) ++out.qa["outside_truth_z_"+name];
    if (c && !in_vertex_window(m.production_z)) ++out.qa["reco_from_outside_truth_z_"+name];
    v.truth_dr=NAN;
    v.truth_region=truth_ok ? cone(truth,eta,std::atan2(m.py,m.px),v.truth_dr) : Outside;
    v.reco_dr=NAN;
    if (c) v.reco_region=cone(reco,c->eta,c->phi,v.reco_dr);
    // The union keeps truth losses, reco feed-in and the inclusive control.
    if (!v.truth_region && !v.reco_region && !(truth_ok && inclusive(std::hypot(m.px,m.py),eta)) &&
        !(c && inclusive(c->pt,c->eta))) continue;
    v.mother_id=m.id; v.pdg=m.pdg; v.primary_id=m.primary_id; v.parent_id=m.parent_id;
    v.parent_pdg=m.parent_pdg; v.xi_origin=m.xi_origin; v.xi_root=m.xi_root;
    for (const auto& p:tracks.pairs) {
      if (p.first.silicon && p.second.silicon) {
        v.silicon_pair=true;
        if (p.first.bc0 && p.second.bc0) v.silicon_bc0=true;
      }
    }
    v.covered=tracks.covered; v.pair=!tracks.pairs.empty(); v.selected=c!=nullptr;
    v.px=m.px; v.py=m.py; v.pz=m.pz; v.e=m.e;
    for (int a=0;a<2;++a)
    {
      const auto &d=m.d[a];
      v.daughter_id[a]=d.id; v.daughter_pdg[a]=d.pdg;
      v.daughter_px[a]=d.px; v.daughter_py[a]=d.py; v.daughter_pz[a]=d.pz; v.daughter_e[a]=d.e;
      v.reco_id[a]=std::numeric_limits<unsigned>::max();
      if (c) v.reco_id[a]=c->id[c->daughter_pdg[0]==d.pdg ? 0 : 1];
    }
    if (c) {v.reco_pt=c->pt; v.reco_eta=c->eta; v.reco_phi=c->phi; v.reco_mass=c->mass;}
    else v.reco_pt=v.reco_eta=v.reco_phi=v.reco_mass=NAN;
    result.mothers.push_back(v);
  }
  return result;
}

inline Mother unpack(const MatchedV0 &v)
{
  Mother m{v.mother_id,v.pdg,v.parent_id,v.parent_pdg,v.primary_id,v.xi_origin,v.px,v.py,v.pz,v.e,{},v.xi_root};
  for (int i=0;i<2;++i)
    m.d[i]={v.daughter_id[i],v.daughter_pdg[i],v.daughter_px[i],v.daughter_py[i],v.daughter_pz[i],v.daughter_e[i]};
  m.production_z=v.truth_production_z;
  return m;
}
}
