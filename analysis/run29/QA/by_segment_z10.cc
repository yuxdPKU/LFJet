// Independent scalar audit of the z10 matching blocks, before plot aggregation.
// Rows are per segment. The MC input loss and any mix of conditions remain visible.
#include "geometric_acceptance/mother_counts.h"
#include "mc/manifest.h"
#include <array>
#include <cstdio>
#include <fstream>
#include <filesystem>
#include <iostream>
#include <stdexcept>
#include <tuple>
#include <map>
namespace fs=std::filesystem;
using namespace lfmc;
using std::string;
struct QABin {
 long long t=0,a=0,pair=0,s=0,m=0,f=0,r=0,r_out=0,xi=0;
 void fill(const MatchedV0 &v,bool isTruth,bool isReco,bool acc,bool primary,bool cascade) {
  if(primary&&isTruth) {
   ++t; a+=acc;pair+=v.pair;s+=v.silicon_pair;m+=acc&&v.pair;f+=v.selected;
  }
  if(isReco){
   r+=primary;r_out+=primary&&!in_vertex_window(v.truth_production_z);xi+=cascade;
  }
 }
};
using Regions=std::array<QABin,5>;
struct Row {int input=0,kept=0;std::array<Regions,3> data;};
int main(int argc,char**argv)try{
 if(argc!=5)throw std::runtime_error("usage BASE SAMPLE FIRST OUT");
 const string which=argv[2];
 const int first=std::stoi(argv[3]);
 const std::map<string,std::pair<double,double>> slices{{"MB",{0.,10.}},{"Jet10GeV",{10.,14.}},{"Jet12GeV",{14.,21.}},{"Jet20GeV",{21.,32.}}};
 const auto &slice=slices.at(which);
 if(first!=0&&first!=5000)throw std::runtime_error("first segment must be 0 or 5000");
 const fs::path out=argv[4],src=fs::path(argv[1])/which/"match/full_40000_eta07_z10";
 std::vector<Row> rows(5000);
 int pids[]={310,3122,-3122};
 MotherCounts mothers((fs::path(argv[1])/which/"merge/full_40000/all_mctruth_29.root").string(),which,slice.first,slice.second);
 mothers.beginAt(first);
 const Cuts cuts{slice.first,slice.second,-1.,15.,0.};
 std::vector<Counts> all_eta(5000);
 for(int index=first;index<first+5000;index+=500){
  char name[96];std::snprintf(name,sizeof(name),"matched_%06d_%06d.root",index,index+499);
  read_match((src/name).string(),which,expected_code,15,[&](const auto& e,const auto& vs,const auto& candidates) {
   if(e.segment<index||e.segment>=index+500)throw std::runtime_error("wrong segment");
   auto& row=rows.at(e.segment-first);row.input++;
   mothers.consume(e,all_eta.at(e.segment-first),cuts);
   if(!(e.lead_truth_pt>=slice.first&&e.lead_truth_pt<slice.second))return;
   row.kept++;
   for(const auto& os:candidates)if(os.selected&&!in_vertex_window(os.reco_pv_z))throw std::runtime_error("bad candidate PV");
   for(const auto& v:vs) {
    auto m=unpack(v);const auto code=origin(m); const bool pri=code=="Primary",cascade=code=="XiCharged"||code=="XiNeutral";
    if(!pri&&!cascade)continue;
    if(v.selected&&(!in_vertex_window(v.reco_pv_z)||!v.pair||!v.silicon_bc0))throw std::runtime_error("non-nested candidate");
    bool ti=truth_fiducial(pseudorapidity(m.px,m.py,m.pz),v.truth_production_z) && lambda_ks_jet::v0_pt_bin(std::hypot(m.px,m.py))>=0;
    bool ri=v.selected && std::abs(v.reco_eta)<1.1 && lambda_ks_jet::v0_pt_bin(v.reco_pt)>=0;
    bool acc=accepted(m,0.);
    auto &d=row.data.at(m.pdg==310?0:m.pdg==3122?1:2);
    d[0].fill(v,ti,ri,acc,pri,cascade);
    for(int j=1;j<=3;j++)d[j].fill(v,ti&&v.truth_region==j,ri&&v.reco_region==j,acc,pri,cascade);
    d[4].fill(v,ti&&v.truth_region==1&&e.truth_jet_pt>10.,ri&&v.reco_region==1&&e.reco_jet_pt>10.,acc,pri,cascade);
   }
  });
  std::cout<<which<<" "<<index+499<<" complete"<<std::endl;
 }
 std::ofstream f(out);f.exceptions(std::ios::badbit|std::ios::failbit);
 f<<"sample,segment,input,stitched,pdg,region,T,A,Pair,S,M,F,R,R_z_feed_in,Xi\n";
 const char* label[]={"Inclusive","JC5","PCplus5","PCminus5","JC10"};
 for(int n=0;n<5000;n++){
  auto &e=rows.at(n);
  if(e.input!=1000)throw std::runtime_error("event count error");
  for(size_t h=0;h<3;h++)for(size_t j=0;j<5;j++) {
   auto &v=e.data[h][j];
   if(j==0){
    v.t=0;
    for(int bin=0;bin<8;++bin){
      auto key="B,"+lfmc::index(species(pids[h]),"Inclusive","all",bin)+"T";
      auto hit=all_eta[n].find(key);
      if(hit!=all_eta[n].end())v.t+=hit->second;
    }
   }
   if(!(v.t>=v.a&&v.a>=v.m&&v.pair>=v.m&&v.t>=v.pair&&v.pair>=v.s&&v.s>=v.f&&v.r>=v.r_out))throw std::runtime_error("bad counts");
   f<<which<<','<<first+n<<','<<e.input<<','<<e.kept<<','<<pids[h]<<','<<label[j]<<','<<v.t<<','<<v.a<<','<<v.pair<<','<<v.s<<','<<v.m<<','<<v.f<<','<<v.r<<','<<v.r_out<<','<<v.xi<<'\n';
  }
 }
 f.close();return 0;
}catch(const std::exception& e){std::cerr<<e.what()<<std::endl;return 2;}
