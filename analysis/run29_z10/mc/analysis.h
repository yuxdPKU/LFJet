#pragma once
#include "../matching/mc_event.h"
#include <map>
#include <string>
#include <limits>

namespace lfmc
{
using Counts = std::map<std::string,long long>;
using std::string;

struct Cuts
{
  double lo, hi, raw_cap, weight, daughter_pt;
};

struct Bin
{
  string region = "out", jet = "none";
  int pt = -1;
  bool valid() const { return region != "out" && pt >= 0; }
  string label() const { return region + "," + jet + "," + std::to_string(pt); }
  bool includes(const string &r, const string &j, int b) const
  {
    return valid() && pt == b && (r == region || (r == "PC" && region != "JC")) &&
           (j == "pt5_inf" || j == jet);
  }
  // Produce the two disjoint jet bins and their union. Pool counts, not efficiencies.
  template<class F> void visit(F fill) const
  {
    if (!valid()) return;
    for (const string &j : {jet,string("pt5_inf")})
    {
      fill(region,j,pt);
      if (region != "JC") fill("PC",j,pt);
    }
  }
};

inline Bin assigned(bool has_ref,float jet_pt,int code,double pt)
{
  using namespace lambda_ks_jet;
  static constexpr const char *names[]={"out","JC","PC+","PC-"};
  if (code<0 || code>3 || (!has_ref && code)) throw std::runtime_error("Invalid cone association");
  return {names[code],has_ref ? cone_jet_bins[jet_pt_bin(jet_pt)] : "none",v0_pt_bin(pt)};
}

inline Bin locate(const Ref &ref,double pt,double eta,double phi)
{
  float dr;
  return assigned(bool(ref),ref?ref->pt:0,cone(ref,eta,phi,dr),pt);
}

inline string index(const string &s, const string &r, const string &j, int b)
{
  return s + "," + r + "," + j + "," + std::to_string(b) + ",";
}

inline void analyze_match(Counts &n,const MatchEvent &ev,const std::vector<MatchedV0> &mothers,
                          const std::vector<MatchedOS> &candidates,const Cuts &cuts)
{
  ++n["Q,input"];
  const double lead=ev.lead_truth_pt;
  ++n["L,"+std::to_string(int(std::min(lead,100.)))];
  if (!(lead >= cuts.lo && lead < cuts.hi))
  {
    ++n[lead >= cuts.hi ? "Q,above_slice" : "Q,below_slice"];
    return;
  }
  ++n["Q,kept"];
  for (const auto &[key,value]:ev.qa) n["Q,"+key]+=value;
  if (cuts.raw_cap>0 && ev.max_raw_pt>cuts.raw_cap) ++n["Q,above_preliminary_raw_cap"];
  for (const auto &os:candidates)
  {
    if (!os.selected) continue;
    if (!in_vertex_window(os.reco_pv_z)) throw std::runtime_error("Selected OS failed KFP PV z");
    const auto pos=assigned(ev.reco_ref,ev.reco_jet_pt,os.region,os.pt);
    const int mb=fit_mass_bin(os.pdg,os.mass);
    if (mb<0) throw std::runtime_error("Invalid selected mass bin");
    pos.visit([&](const auto &r,const auto &j,int b) {
      if (r=="JC" || r=="PC") ++n["M,"+index(species(os.pdg),r,j,b)+std::to_string(mb)];
    });
  }
  for (const auto &v:mothers)
  {
    const auto m=unpack(v);
    const auto name=species(m.pdg), source=origin(m);
    const double eta=pseudorapidity(m.px,m.py,m.pz);
    // The truth window never vetoes reco yields. Truth outside may migrate in.
    const bool fiducial=truth_fiducial(eta,v.truth_production_z);
    if (v.selected && !in_vertex_window(v.reco_pv_z)) throw std::runtime_error("Selected V0 failed KFP PV z");
    const auto t=fiducial ? assigned(ev.truth_ref,ev.truth_jet_pt,v.truth_region,std::hypot(m.px,m.py)) : Bin{};
    const auto r=v.selected ? assigned(ev.reco_ref,ev.reco_jet_pt,v.reco_region,v.reco_pt) : Bin{};
    // Exclusive cone/jet bins only. Track losses, reference changes and feed-in.
    if (t.valid() || r.valid())
      ++n["D,"+name+","+source+","+t.label()+","+(v.selected ? r.label() : "lost,none,-1")];

    const bool acc = accepted(m,cuts.daughter_pt);
    const auto count_truth = [&](const string &region,const string &jet,int bin) {
      const auto key = "B," + index(name,region,jet,bin);
      if (source != "Primary") { ++n[key+"T_"+source]; return; }
      ++n[key+"T"];
      if (v.covered) ++n[key+"Covered"];
      if (v.pair) ++n[key+"Pair"];
      if (v.selected) ++n[key+"F"];
      if (acc)
      {
        ++n[key+"A"];
        if (v.pair) ++n[key+"M"];
        if (v.selected) ++n[key+"K"];
      }
      if (v.selected && (region == "Inclusive" ?
          (lambda_ks_jet::v0_pt_bin(v.reco_pt)==bin &&
           std::abs(v.reco_eta)<lambda_ks_jet::v0_eta_acceptance) : r.includes(region,jet,bin)))
        ++n[key+"Same"];
    };
    if (fiducial) t.visit(count_truth);
    if (t.pt >= 0 && fiducial)
      count_truth("Inclusive","all",t.pt);
    if (fiducial && t.pt>=0) {
      // Outside JC is a separate selection. A reference is mandatory. Include PCs.
      const bool outside = ev.truth_ref &&
        lambda_ks_jet::jet_pair(eta,std::atan2(m.py,m.px),
          {ev.truth_jet_pt,ev.truth_jet_eta,ev.truth_jet_phi}).dr>0.4;
      const int eb=std::clamp(int(std::floor((eta+1.1)*5.)),0,10);
      auto count_axis=[&](const string& region,const string& jet) {
        for (int axis:{0,1}) {
          const auto k=string(axis?"E,eta,":"E,pt,")+index(name,region,jet,axis?eb:t.pt);
          if (source!="Primary") {++n[k+"T_"+source];continue;}
          ++n[k+"T"];
          if (v.pair) ++n[k+"Pair"];
          if (v.selected) ++n[k+"F"];
          if (acc) {
            ++n[k+"A"];
            if (v.pair) ++n[k+"M"];
            if (v.silicon_pair) ++n[k+"S"];
            if (v.silicon_bc0) ++n[k+"S0"];
            if (v.selected) ++n[k+"K"];
          }
        }
      };
      count_axis("Inclusive","all");
      if (ev.truth_ref) {
        for(const auto& group:{t.jet,string("pt5_inf")}) {
          if (t.valid()) count_axis(t.region,group);
          if (outside) count_axis("OutsideJC",group);
        }
      }
    }
    if (!v.selected) continue;
    const auto count_reco = [&](const string &region,const string &jet,int bin) {
      const auto k="B,"+index(name,region,jet,bin);
      ++n[k+(source=="Primary" ? "R" : source)];
      if (!in_vertex_window(v.truth_production_z)) {
        if (source=="Primary") ++n[k+"R_z_feed_in"];
        if (source=="XiCharged" || source=="XiNeutral") ++n[k+"Xi_z_feed_in"];
      }
    };
    if (std::abs(v.reco_eta)<lambda_ks_jet::v0_eta_acceptance) r.visit(count_reco);
    if (r.pt >= 0 && std::abs(v.reco_eta)<lambda_ks_jet::v0_eta_acceptance)
      count_reco("Inclusive","all",r.pt);
  }
}

inline void analyze(Counts &n,const Event &ev,const Cuts &cuts)
{
  auto matched=match_event(ev,0,cuts.weight);
  analyze_match(n,matched.event,matched.mothers,matched.candidates,cuts);
}
}
