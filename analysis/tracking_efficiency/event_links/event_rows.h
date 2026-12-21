#pragma once
#include <mc/manifest.h>
#include <TFile.h>
#include <TTree.h>
#include <TNamed.h>
#include <TParameter.h>
#include <algorithm>
#include <cmath>
#include <filesystem>
#include <fstream>
#include <iostream>
#include <iomanip>
#include <limits>
#include <map>
#include <set>
#include <vector>
#include <array>
#include <string>

namespace eventlinks {
namespace fs=std::filesystem;
using std::string;
using std::map;
using std::vector;
using count=long long;
inline void check(bool b,const string& s){ if(!b)throw std::runtime_error(s); }
template<class T> T& get(TFile& f,const char* key) {
 auto* t=f.Get<T>(key);
 if(!t)throw std::runtime_error(string("Missing ")+key+" in "+f.GetName());
 return *t;
}
struct Stream{
 TTree& t; Long64_t n=0;
 Stream(TFile& f,const char* key):t(get<TTree>(f,key)) {
   check(!f.IsZombie()&&!f.TestBit(TFile::kRecovered),f.GetName());
   t.SetBranchStatus("*",0);t.SetCacheSize(16*1024*1024);
 }
 ~Stream(){ t.ResetBranchAddresses(); }
 template<class T> void bind(const char *name,T* location) {
   t.SetBranchStatus(name,1);
   if(t.SetBranchAddress(name,location)!=TTree::kMatch)throw std::runtime_error(string("Wrong type ")+name);
   t.AddBranchToCache(name);
 }
 bool more()const{return n<t.GetEntries();}
 void read(){if(!more()||t.GetEntry(n++)<=0)throw std::runtime_error(t.GetName());}
};
struct Event{
 map<int,bool> linked;
 int nlinks=0;
 count first=-1;
};
struct Rows{
 TFile f;
 Stream index,rows;
 int id=-1,events=0,run=0,segment=0,event=0,tid=0;
 Long64_t first=0,length=0;
 bool found=false;
 unsigned rid=0;
 float weight=0;
 map<int,Event> e;
 Rows(const fs::path& input,const string& sample):f(input.c_str(),"READ"),index(f,"LFJetSegments"),rows(f,"TrackTruthMatches") {
   check(get<TNamed>(f,"LFJetSample").GetTitle()==sample &&
          string(get<TNamed>(f,"LFJetCode").GetTitle())==lfmc::expected_code,"Input provenance mismatch");
   index.bind("segment",&id); index.bind("events",&events);
   index.bind("first_TrackTruthMatches",&first); index.bind("count_TrackTruthMatches",&length);
   rows.bind("run",&run); rows.bind("segment",&segment); rows.bind("event",&event);
   rows.bind("truth_track_id",&tid);rows.bind("reco_track_id",&rid);
   rows.bind("match_weight",&weight); rows.bind("has_reco_match",&found);
 }
 void load(){
   int old=id;
   index.read();
   check(id>old&&first==rows.n&&length>=0&&events==1000,"Segment index mismatch");
   e.clear();
   for(count k=0;k<length;++k){
     rows.read();
     check(run==28&&segment==id&&event>=0,"Invalid track key");
     auto& r=e[event];
     if(r.first<0)r.first=first+k;
     auto x=r.linked.emplace(tid,found);
     if(!found)check(x.second&&weight==0&&rid==std::numeric_limits<unsigned>::max(),"Invalid empty row");
     else {
       check((x.second||x.first->second)&&std::isfinite(weight)&&weight>=0&&rid!=std::numeric_limits<unsigned>::max(),"Invalid positive row");
       if(x.second)++r.nlinks;
     }
   }
   for(const auto& v:e)check(v.second.linked.size()%2==0,"Unpaired truth daughter");
 }
};
inline fs::path resolve(const fs::path& base,const string& sample,const string& tag) {
 return base/sample/"merge"/tag/"all_mc_track_match_28.root";
}
}

