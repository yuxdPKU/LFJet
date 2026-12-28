#pragma once
// The compact matched_v0 only retains the fiducial truth/reco union. Count the
// denominator from generated mothers, joining by event to the original truth jet.
#include "../mc/analysis.h"
#include "../mc/manifest.h"
#include <TFile.h>
#include <TTreeReader.h>
#include <TTreeReaderArray.h>
#include <TTreeReaderValue.h>
#include <TNamed.h>
#include <array>
#include <fstream>
#include <stdexcept>
#include <string>

namespace lfmc {
class MotherCounts {
  using Key=std::pair<int,int>;
  struct Cell { long long t=0,t2=0,a=0,neg=0,pos=0; };
  // Regions: inclusive, reference and outside JC for each threshold,
  // independent MB (no truth-jet stitching), JC and the two PCs.
  using Row=std::array<Cell,9>;
  using Ledger=std::array<std::array<Row,10>,3>;
  Ledger counts[3]{};
  std::string sample;
  double lo,hi;
  TFile file;
  TTreeReader truth;
  TTreeReaderValue<int> seg{truth,"segment"},event{truth,"event"},id{truth,"g4_mother_id"},pdg{truth,"g4_mother_pdg"},
    par{truth,"g4_parent_id"},parent{truth,"g4_parent_pdg"},primary{truth,"g4_primary_id"},xi{truth,"xi_origin"};
  TTreeReaderValue<double> px{truth,"g4_mother_px"},py{truth,"g4_mother_py"},pz{truth,"g4_mother_pz"};
  TTreeReaderArray<double> xyz{truth,"g4_production_vertex_xyz"};
  TTreeReaderValue<bool> target{truth,"g4_target_decay"};
  Key last{-1,-1};
  bool has=false;
  long long rows=0,nevents=0;
  const std::array<std::string,10> regions{{"Inclusive","Outside5","Outside10","MB","JC5","JC10","PCplus5","PCplus10","PCminus5","PCminus10"}};
  const std::array<std::string,3> species{{"Kshort","Lambda","LambdaBar"}};
public:
  MotherCounts(const std::string& path,const std::string& s,double l,double h):
    sample(s),lo(l),hi(h),file(path.c_str(),"READ"),truth("truth_v0",&file) {
    if(file.IsZombie() || file.TestBit(TFile::kRecovered))throw std::runtime_error(path);
    auto *code=file.Get<TNamed>("LFJetCode"), *name=file.Get<TNamed>("LFJetSample");
    if (!code || std::string(code->GetTitle())!=expected_code || !name || s!=name->GetTitle())throw std::runtime_error("Unexpected truth identity "+s);
    has=truth.Next();
  }
  // The optional segment audit reads one half of the merge at a time.
  void beginAt(int first){
    if(nevents!=0)throw std::logic_error("Cannot change a live truth stream");
    while(has && *seg<first){++rows;has=truth.Next();}
  }
  void consume(const MatchEvent &e, Counts &out, const Cuts &cuts){
    const Key now{e.segment,e.event};
    if(now<=last)throw std::runtime_error("Non-monotone match events");
    last=now;++nevents;
    if(!has || Key{*seg,*event}>now)return;
    if(Key{*seg,*event}<now)throw std::runtime_error("Truth mother event missing in match "+sample);
    bool keep=e.lead_truth_pt>=lo && e.lead_truth_pt<hi;
    const int fold=e.segment%2?2:1;
    std::array<int,270> multiplicity{};
    std::vector<int> touched;
    do {
      ++rows;
      if(!keep && sample!="MB")continue;
      if(!*target || xyz.GetSize()!=3)throw std::runtime_error("Invalid mother row");
      const double pt=std::hypot(*px,*py);
      const int bin=lambda_ks_jet::v0_pt_bin(pt);
      if(bin<0 || !in_vertex_window(xyz[2]))continue;
      Mother m{};
      m.id=*id;m.pdg=*pdg;m.parent_id=*par;m.parent_pdg=*parent;m.primary_id=*primary;m.xi_origin=*xi;
      if(origin(m)!="Primary")continue;
      const int sp=m.pdg==310?0:m.pdg==3122?1:m.pdg==-3122?2:-1;
      if(sp<0) throw std::runtime_error("Species");
      const double eta=pseudorapidity(*px,*py,*pz);
      if(!std::isfinite(eta))throw std::runtime_error("Undefined truth eta");
      m.px=*px;m.py=*py;m.pz=*pz;m.production_z=xyz[2];
      count_broad_truth(out,e,m,cuts);
      const bool acc=std::abs(eta)<lambda_ks_jet::v0_eta_acceptance;
      auto fill=[&](int region){
        for(int ib : {bin,8}){
          int k=(sp*10+region)*9+ib;
          if(multiplicity[k]++==0)touched.push_back(k);
          for(int j:{0,fold}){
            auto &v=counts[j][sp][region][ib];++v.t;
            if(acc)++v.a;else if(eta<0)++v.neg;else ++v.pos;
          }
        }
      };
      if(sample=="MB")fill(3);
      if(!keep)continue;
      fill(0);
      if(!e.truth_ref)continue;
      const auto pair=lambda_ks_jet::jet_pair(eta,std::atan2(*py,*px),{e.truth_jet_pt,e.truth_jet_eta,e.truth_jet_phi});
      auto both=[&](int k){fill(k);if(e.truth_jet_pt>10.)fill(k+1);};
      if(pair.dr>0.4)both(1);
      auto reg=lambda_ks_jet::jet_region(pair,.4);
      if(reg==lambda_ks_jet::JetRegion::InJet)both(4);
      if(reg==lambda_ks_jet::JetRegion::OutOfJet)both(pair.dphi>0?6:8);
    } while((has=truth.Next()) && Key{*seg,*event}==now);
    for(int k:touched)for(int j:{0,fold})counts[j][k/90][(k/9)%10][k%9].t2+=1LL*multiplicity[k]*multiplicity[k];
  }
  void finish(std::ostream &out){
    if(has || rows!=file.Get<TTree>("truth_v0")->GetEntries() || truth.GetEntryStatus()!=TTreeReader::kEntryBeyondEnd)
      throw std::runtime_error("Incomplete truth coverage for "+sample);
    std::cerr<<sample<<" events="<<nevents<<" truth_v0="<<rows<<std::endl;
    for(int f=0;f<3;++f)for(int s=0;s<3;++s)for(int g=0;g<10;++g)for(int b=0;b<9;++b){
      if(g==3 && sample!="MB")continue;
      auto &q=counts[f][s][g][b];
      out<<sample<<','<<regions[g]<<','<<species[s]<<','<<(b==8?"all":"pt")<<','<<(b==8?0:b)
         <<','<<q.t<<','<<q.t2<<','<<q.a<<','<<(f==0?"all":f==1?"train":"test")<<','<<q.neg<<','<<q.pos<<'\n';
    }
  }
};
}
