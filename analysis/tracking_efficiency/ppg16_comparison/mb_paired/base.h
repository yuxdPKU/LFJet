#pragma once
// Run 28 merged MB truth and daughter links. All comparison numerators use truth bins.
// One segment in memory at a time. Never use the row number as the particle identity.
#include <mc/analysis.h>
#include <include/lfjet_csv.h>
#include <array>
#include <iostream>
#include <mc/manifest.h>
#include <TFile.h>
#include <TNamed.h>
#include <TParameter.h>
#include <TTree.h>
#include <set>
#include <memory>
#include <chrono>
#include <include/lfjet_hash.h>
#include <sstream>
#include <iomanip>

namespace lftrack
{
using std::string; using std::vector; namespace fs=std::filesystem;
void require(bool b,const char* m){if(!b)throw std::runtime_error(m);}
template<class T> T* get(TFile &file,const char* name)
{
  auto* ptr=file.Get<T>(name);
  if(!ptr)throw std::runtime_error(string("Missing ")+name+" in "+file.GetName());
  return ptr;
}
void check_file(TFile &f)
{
  if (f.IsZombie() || f.TestBit(TFile::kRecovered)) throw std::runtime_error(string("Bad ROOT file ")+f.GetName());
}
struct Tree
{
  TTree *t;
  Long64_t pos=0,n;
  Tree(TFile &file,const char* name):t(get<TTree>(file,name)),n(t->GetEntries()){
    t->SetBranchStatus("*",0);
    t->SetCacheSize(std::min<Long64_t>(4096*1024,std::max<Long64_t>(32768,t->GetZipBytes())));
  }
  ~Tree(){t->ResetBranchAddresses();}
  template<class T> void field(const char* name,T* p,int len=1){
    auto *leaf=t->GetLeaf(name);
    if(!leaf || leaf->GetLenStatic()!=len || leaf->GetLeafCount())throw std::runtime_error(string("Bad field ")+t->GetName()+"."+name);
    t->SetBranchStatus(name,1);
    if(t->SetBranchAddress(name,p)!=TTree::kMatch)throw std::runtime_error(string("Branch mismatch ")+name);
    t->AddBranchToCache(name);
  }
  void next(){
    if (pos>=n || t->GetEntry(pos++)<=0)throw std::runtime_error(string("Read failed ")+t->GetName()+" row "+std::to_string(pos));
  }
};
template<typename T> struct Vec {
  vector<T> data;
  vector<T>* ptr=&data;
  void bind(Tree& tree,const char* key){
    tree.t->SetBranchStatus(key,1);
    require(tree.t->SetBranchAddress(key,&ptr)==TTree::kMatch,key);
    tree.t->AddBranchToCache(key);
  }
  T at(int i) const { require(ptr && ptr->size()==2,"expected two daughters");return ptr->at(i); }
};
struct Link {unsigned rid; float weight; bool mvtx, intt, valid; short bc;};
struct Event { double z; bool slice; lfmc::Ref ref;std::map<int,vector<Link>> links; std::set<int> mids;};
struct Flags {
  bool bare=false, pair=false, anySi=false,mvtx=false,both=false,sameBC=false,bothBC0=false; 
  Flags(const vector<Link>& x,const vector<Link>&y){
    for(const auto &a:x)for(const auto &b:y)if(a.rid!=b.rid){
      bare=true;
      if(a.weight<=15||b.weight<=15)continue;
      pair=true;
      if((a.mvtx||a.intt)&&(b.mvtx||b.intt))anySi=true;
      if(a.mvtx&&b.mvtx){
        mvtx=true;
        if(a.valid&&b.valid&&a.bc==b.bc)sameBC=true;
        if(a.intt&&b.intt){
          both=true;
          if(a.valid&&b.valid&&a.bc==0&&b.bc==0)bothBC0=true;
        }
      }
    }
  }
};
const vector<double> bins{.5,.6,.7,.8,.9,1.,1.1,1.2,1.3,1.4,1.5,1.8,2.1,2.4,2.7,3.,4.};
const vector<double> lf{.5,.8,1.1,1.4,1.8,2.2,3.,4.,5.};
const vector<double> coarse{.5,.8,1.1,1.4,1.8,2.2,3.,4.};
const vector<string> names{"Kshort","Lambda","LambdaBar","LambdaBoth"};

}
