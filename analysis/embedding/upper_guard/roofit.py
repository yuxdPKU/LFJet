"""Production likelihood replay. Use float32 input masses and double fit edges."""
import numpy as np,csv,ROOT as R
R.gROOT.SetBatch(True)
R.RooMsgService.instance().setGlobalKillBelow(R.RooFit.ERROR)
assert R.gInterpreter.Declare(r"""
#include <RooRealVar.h>
#include <RooConstVar.h>
#include <RooGaussian.h>
#include <RooBernstein.h>
#include <RooAddPdf.h>
#include <RooDataSet.h>
#include <RooFitResult.h>
#include <TH1D.h>
std::vector<double> studyfit(bool ks, int n, const float *m,const double *w,bool weighted){
 const double lo=ks?.4:1.1,hi=ks?.6:1.135, left=ks?.470:1.108,right=ks?.510:1.120;
 TH1D h("tmp","",ks?200:140,lo,hi);h.SetDirectory(nullptr);
 RooRealVar mass("mass","mass",lo,hi),weight("weight","weight",0.,1.e10);
 RooArgSet obs(mass);if(weighted)obs.add(weight);
 RooDataSet data("opposite_sign","",obs,weighted?RooFit::WeightVar(weight):RooCmdArg::none());
 for(int i=0;i<n;i++){mass.setVal(m[i]);data.add(obs,w[i]);h.Fill(m[i],w[i]);}
 const double N=h.Integral(),width=hi-lo;
 RooRealVar mean("mean","",ks?.4976:1.1157,lo,hi),sigma("sigma","",ks?.005:.002,h.GetBinWidth(1)/5,width/4);
 RooGaussian signal("signal_pdf","",mass,mean,sigma);
 RooConstVar b0("b0","",1.); RooRealVar b1("b1","",1.,0.,100.),b2("b2","",1.,0.,100.);
 RooBernstein bg("background_pdf","",mass,RooArgList(b0,b1,b2));
 double q=h.Integral(h.FindFixBin(left+1e-9),h.FindFixBin(right-1e-9)), f=(right-left)/width;
 double seed=std::clamp(q-(N-q)*f/(1-f),.05*N,.9*N);
 RooRealVar ns("N_signal_fit_range","",seed,0.,2*N), nb("N_background_fit_range","",N-seed,0.,2*N);
 RooAddPdf model("model","",RooArgList(signal,bg),RooArgList(ns,nb));
 std::unique_ptr<RooFitResult> res(model.fitTo(data,RooFit::Extended(true),RooFit::Save(true),RooFit::PrintLevel(-1),RooFit::Offset(true),RooFit::SumW2Error(false)));
 return {N,ns.getVal(),ns.getError(),mean.getVal(),sigma.getVal(),b1.getVal(),b2.getVal(),nb.getVal(),double(res->status()),double(res->covQual()),res->edm()};
}
""")
def fit(sp,m,w=None):
 m=np.ascontiguousarray(m,'f')
 unit=w is None
 w=np.ones(len(m)) if unit else np.ascontiguousarray(w,'d')
 if len(m)<12:return [sum(w)]+[np.nan]*7+[99,0,np.nan]
 return list(R.studyfit(sp==0,len(m),m,w,not unit))
