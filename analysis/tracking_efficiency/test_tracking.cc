// Exercise ambiguous truth/reco associations without any MC event files.
#include "pair_diagnostics.h"
int main()
try
{
  using namespace lftrack;
  lfmc::Mother m{};
  m.pdg=3122;
  m.d[0]={-4,-211,.10f,0,0,.2f};
  m.d[1]={-5,2212,.52f,0,0,1.1f};
  lfmc::Event event{};
  auto evaluate=[&](State want) {
    auto x=diagnose(m,event,3.0);
    require(x.at(15)==want,"Unexpected category");
    auto match=lfmc::track_pairs(m,event,15.);
    require((!match.pairs.empty())==(want==Pass) && match.covered==(want!=Missing),"Nominal mismatch");
    for (auto w:thresholds)
      require((x.at(w)==Pass)==!lfmc::track_pairs(m,event,w).pairs.empty(),"Scan mismatch");
    return x;
  };
  evaluate(Missing);
  auto &pi=event.links[-4];
  auto &p=event.links[-5];
  evaluate(Neither);
  p={{1,47,false,false}};evaluate(First);
  pi={{1,48,false,false}};evaluate(Shared);
  pi.push_back({2,15,true,true});
  auto x=evaluate(Weak);
  require(x.at(10)==Pass && x.pair_score==15 && x.best[1]==48,"Equal threshold or shared track");
  p.push_back({3,16,false,false});
  x=evaluate(Pass);
  require(x.pair_score==16 && x.pt[0]>x.pt[1],"Wrong daughter order or subleading link ignored");
  Cell c;c.fill(x);c.check();
  p.clear();evaluate(Second);
  std::swap(m.d[0],m.d[1]);evaluate(Second);
  m.pdg=-3122;m.d[0].pdg=-2212;m.d[1].pdg=211;evaluate(Second);
  m.pdg=310;m.d[0].pdg=-211;evaluate(First);
  require(idx(rEdges,4)==4 && idx(ptEdges,0.2)==4 && idx(wEdges,15)==3,"Histogram edge");
  bool bad=false;
  try{m.d[1].pdg=-211;diagnose(m,event,0.);}catch(const std::runtime_error &){bad=true;}
  require(bad,"Accepted wrong mass hypothesis");
  std::cout<<"PASS: role ordering, empty/missing, ambiguous links, threshold equality, alternate IDs, silicon/BC independence, profiles\n";
  return 0;
}
catch(const std::exception &ex){std::cerr<<ex.what()<<'\n';return 1;}
