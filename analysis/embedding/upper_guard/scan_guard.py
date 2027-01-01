import ROOT as R,os,csv
from pathlib import Path
R.gROOT.SetBatch(True)
lf=Path(os.environ['G']).parents[1]
R.gInterpreter.AddIncludePath(str(lf/'analysis/include'))
runs=[int(x['run'])for x in csv.DictReader((Path(os.environ['LF_FITS']).parent/'QA/run_by_run/run_exposure.csv').open())]
assert len(set(runs))==len(runs)==110
assert R.gInterpreter.Declare(r"""
#include "jet_mass_spectra.h"
#include <fstream>
#include <iomanip>
void guard_data(const std::vector<int>& runs,bool ks){
 using namespace lambda_ks_jet;
 std::ofstream g(ks?"k.csv":"b.csv");g<<std::setprecision(10);
 g<<"pt,jet,mass\n";
 if(!visit_matched_candidates("guard","/sphenix/u/xyu3/hftg01/LFJet/run3pp/match/run3pp_ana591_track50_20261227/v0_jet_matched_%d.root",runs,ks,4,.4,[&](const MassPair &p){
 const auto& x=p.candidate;
 if(p.like_sign||p.region!=JetRegion::InJet||x.silicon!=SiliconCategory::Match||!(x.pt>4))return;
 if(ks?(x.mass<.4||x.mass>=.6):(x.mass<1.1||x.mass>=1.135))return;
 g<<x.pt<<","<<p.jet_pt<<","<<x.mass<<"\n";
 }))throw std::runtime_error("incomplete run");
}
""")
for ks in [True,False]:R.guard_data(runs,ks)
