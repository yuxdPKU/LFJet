#pragma once
#include <TLeaf.h>
#include <filesystem>
#include <matching/mc_event.h>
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

namespace purity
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
    t->SetCacheSize(16*1024*1024);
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
struct Channel
{
  TFile file;
  int id=-1,events=0,run=0,seg=-1,event=-1;
  Long64_t first=0,count=0;
  Tree index,rows;
  Channel(const fs::path &path,const string &sample,const char* name):
    file(path.c_str(),"READ"),index(file,"LFJetSegments"),rows(file,name)
  {
    check_file(file);
    if(get<TNamed>(file,"LFJetSample")->GetTitle()!=sample ||
       string(get<TNamed>(file,"LFJetCode")->GetTitle())!=lfmc::expected_code)
      throw std::runtime_error("Merged input provenance mismatch in "+path.string()+
                               " (sample "+sample+", expected code "+lfmc::expected_code+")");
    index.field("segment",&id);index.field("events",&events);
    index.field(("first_"+string(name)).c_str(),&first);
    index.field(("count_"+string(name)).c_str(),&count);
    const bool reco = string(name)=="DecayTree";
    rows.field(reco?"runNumber":"run",&run); rows.field("segment",&seg); rows.field(reco?"eventNumber":"event",&event);
  }
  void begin(int key){
    index.next();
    require(id==key && first==rows.pos && count>=0 && first+count<=rows.n && events==1000,"Invalid segment metadata");
  }
  void next(){
    rows.next();
    require(run==29 && seg==id && event>=0,"Segment/entry mismatch");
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
}
