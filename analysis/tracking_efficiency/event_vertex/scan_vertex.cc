// Associate frozen accepted mothers to the generated event vertex and all daughter links.
// One segment in memory at a time. Never use the row number as the particle identity.
#include "../pair_diagnostics.h"
#include <mc/manifest.h>
#include <TFile.h>
#include <TNamed.h>
#include <TParameter.h>
#include <TTree.h>
#include <set>
#include <memory>
#include <chrono>

namespace lftrack
{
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
    require(get<TNamed>(file,"LFJetSample")->GetTitle()==sample &&
            string(get<TNamed>(file,"LFJetCode")->GetTitle())==lfmc::expected_code,"Merged provenance mismatch");
    index.field("segment",&id);index.field("events",&events);
    index.field(("first_"+string(name)).c_str(),&first);
    index.field(("count_"+string(name)).c_str(),&count);
    rows.field("run",&run);rows.field("segment",&seg);rows.field("event",&event);
  }
  void begin(int key){
    index.next();
    require(id==key && first==rows.pos && count>=0 && first+count<=rows.n && events==1000,"Invalid segment metadata");
  }
  void next(){
    rows.next();
    require(run==28 && seg==id && event>=0,"Segment/entry mismatch");
  }
};
struct Context
{
  double z=0;
  lfmc::Event reco;
};
struct Supplements
{
  Channel truth,links;
  std::map<int,Context> contexts;
  int tid=0;
  bool has=false;
  double z=0;
  unsigned rid=0;
  float weight=0;
  bool found=false;
  long long n=0;
  Supplements(const fs::path& path,const string& s):
    truth(path/"all_mctruth_28.root",s,"truth_jet"),
    links(path/"all_mc_track_match_28.root",s,"TrackTruthMatches")
  {
    require(truth.index.n==links.index.n,"Segment count differs");
    truth.rows.field("has_truth_pv",&has);
    truth.rows.field("truth_pv_z",&z);
    links.rows.field("truth_track_id",&tid);links.rows.field("reco_track_id",&rid);
    links.rows.field("match_weight",&weight);links.rows.field("has_reco_match",&found);
  }
  void load(int id){
    contexts.clear();
    truth.begin(id);links.begin(id);
    for(Long64_t k=0;k<truth.count;++k){
      truth.next();
      require(has && std::isfinite(z) && contexts.try_emplace(truth.event).second,"Missing or duplicated primary vertex");
      contexts.at(truth.event).z=z;
    }
    for(Long64_t k=0;k<links.count;++k){
      links.next();
      auto &l=contexts.at(links.event).reco.links;
      auto [it,fresh]=l.try_emplace(tid);
      auto &v=it->second;
      if(!found){
        require(fresh && weight==0 && rid==std::numeric_limits<unsigned>::max(),"Invalid unmatched placeholder");
        continue;
      }
      require((fresh || !v.empty()) && std::isfinite(weight) && weight>=0 && rid!=std::numeric_limits<unsigned>::max(),"Bad link");
      for(const auto &old:v)require(old.id!=rid,"Duplicate link");
      v.push_back({rid,weight,false,false}); // Bunch crossing and silicon requirements belong to selection.
    }
    ++n;
  }
};
struct Scan
{
  using Key=std::tuple<string,string,string,int>;
  std::map<Key,Counts> profile;
  bool jetrow=false;
  void save(const fs::path& out)const{
    std::ofstream file(out/"vertex_counts.csv");
    file.exceptions(std::ios::badbit|std::ios::failbit);
    file<<"sample,species,region,jet,bin,zlow_cm,other,jet_entry,"<<fields<<'\n';
    for (const auto &[key,c]:profile){
      const auto &[h,j,k,z]=key;
      file<<sample.name<<','<<h<<','<<j<<','<<z<<','<<k;write(file,c);
    }
    file.close();
  }
  Sample sample;
  Supplements aux;
  long long input=0,kept=0,checked=0;
  int current=-1,in_segment=0,last_event=-1;
  Scan(const Sample& s,const fs::path& merge):sample(s),aux(merge,s.name){}
  void process(const lfmc::MatchedV0& v,bool has_ref,float jet_pt,int ev){
    auto m=lfmc::unpack(v);
    if(lfmc::origin(m)!="Primary" || !lfmc::accepted(m,0))return;
    const auto pos=lfmc::assigned(has_ref,jet_pt,v.truth_region,std::hypot(m.px,m.py));
    if(pos.pt<0 || !(std::abs(lfmc::pseudorapidity(m.px,m.py,m.pz))<lambda_ks_jet::v0_eta_acceptance))return;
    auto &extra=aux.contexts.at(ev);
    const auto &links=extra.reco.links;
    const auto y=diagnose(m,extra.reco,0.);
    const State state=y.at(nominal);
    require(v.covered && state!=Missing && v.pair==(state==Pass),"V2 comparison failed");
    ++checked;
    int other=0;
    for (const auto &[id,list]:links){
      if(id==m.d[0].id || id==m.d[1].id)continue;
      if(!list.empty()){other=2;break;}
      other=1;
    }
    const auto h=lfmc::species(m.pdg);
    const string mark=std::to_string(other)+","+std::to_string(int(jetrow));
    int z=5*int(std::floor(extra.z/5.));
    const auto add=[&](const string &reg,const string &jet,int b){
       if(jet=="pt5_10" || reg=="PC")return;
       profile[{h,reg+","+jet+","+std::to_string(b),mark,z}].fill(state);
    };
    add("Inclusive","all",pos.pt);pos.visit(add);
  }
  void block(const fs::path &path){
    TFile f(path.c_str(),"READ");check_file(f);
    require(string(get<TNamed>(f,"lfmc_match_selection")->GetTitle())=="eta11-leading-v1" &&
            get<TParameter<int>>(f,"lfmc_match_version")->GetVal()==1 &&
            get<TNamed>(f,"lfmc_match_sample")->GetTitle()==sample.name &&
            string(get<TNamed>(f,"lfmc_match_digest")->GetTitle())==lfmc::expected_code &&
            get<TParameter<double>>(f,"lfmc_match_min_weight")->GetVal()==nominal,"Unexpected match metadata "+path.string());
    int run,seg,ev,r2,s2,e2;
    unsigned count;
    bool ref;
    float jet_pt;
    double lead;
    lfmc::MatchedV0 v;
    Tree events(f,"match_events"),mothers(f,"matched_v0");
    events.field("run",&run);events.field("segment",&seg);events.field("event",&ev);
    events.field("has_reco_jets",&jetrow);events.field("truth_ref",&ref);events.field("truth_jet_pt",&jet_pt);
    events.field("lead_truth_pt",&lead);events.field("n_matched_v0",&count);
    mothers.field("run",&r2);mothers.field("segment",&s2);mothers.field("event",&e2);
#define B(k) mothers.field(#k,&v.k)
    B(mother_id);B(pdg);B(primary_id);B(parent_id);B(parent_pdg);B(xi_origin);B(xi_root);
    B(covered);B(pair);B(px);B(py);B(pz);B(truth_region);
#undef B
#define D(k) mothers.field(#k,v.k,2)
    D(daughter_id);D(daughter_pdg);D(daughter_px);D(daughter_py);D(daughter_pz);
#undef D
    while(events.pos<events.n){
      events.next();
      if(seg!=current){
        require(seg>current && (current<0||in_segment==1000),"Unexpected segment change");
        current=seg;last_event=-1;in_segment=0;
        aux.load(seg);
      }
      if(run!=28||ev<=last_event||!std::isfinite(lead))throw std::runtime_error("Bad event key");
      last_event=ev;++input;++in_segment;
      const bool use=lead>=sample.lo && lead<sample.hi;
      if (use)++kept;
      for(unsigned j=0;j<count;++j){
        mothers.next();
        if (r2!=run || s2!=seg || e2!=ev) throw std::runtime_error("V0 row mismatch");
        if(use)process(v,ref,jet_pt,ev);
      }
    }
    require(mothers.pos==mothers.n && in_segment==1000,"Unconsumed V0 rows or partial segment");
    std::cout<<sample.name<<" "<<path.filename()<<" events "<<input<<" in slice "<<kept<<" checked A "<<checked<<std::endl;
  }
  void finish(){
    require(input==sample.input && kept==sample.kept && aux.n*1000==input,"Exposure or stitching mismatch");
    for(const auto *p:{&aux.truth,&aux.links})require(p->index.pos==p->index.n && p->rows.pos==p->rows.n,"Missing supplemental segments");
  }
};
}
int main(int argc,char**argv)
try
{
  using namespace lftrack;
  if(argc<6 || argc>7)throw std::runtime_error("scan_vertex BASE SNAPSHOT SAMPLE WEIGHTS OUTPUT [--first-block]");
  const fs::path base=fs::path(argv[1])/argv[3],out=argv[5];
  string tag=argv[2],name=argv[3];
  bool quick=argc==7;
  require(!quick || string(argv[6])=="--first-block","Invalid pilot option");
  const auto all=read_weights(argv[4]);
  const auto it=std::find_if(all.begin(),all.end(),[&](const auto &s){return s.name==name;});
  require(it!=all.end(),"Unknown sample");
  const auto folder=base/"match"/(tag+"_eta11");
  vector<fs::path> paths;
  for(const auto &p:fs::directory_iterator(folder)){
    auto n=p.path().filename().string();
    if(n.size()==26 && n.substr(0,8)=="matched_" && n.substr(n.size()-5)==".root")paths.push_back(p.path());
  }
  require(!paths.empty(),"No matched blocks in "+folder.string());
  std::sort(paths.begin(),paths.end());
  Scan scan(*it,base/"merge"/tag);
  for(const auto &p:paths){scan.block(p);if(quick)break;}
  if(!quick)scan.finish();
  require(fs::create_directory(out),"Output exists "+out.string());
  scan.save(out);
  std::ofstream meta(out/(quick?"pilot.txt":"complete.txt"));
  meta<<tag<<' '<<name<<' '<<scan.input<<' '<<scan.kept<<' '<<scan.checked<<'\n';
  meta.close();require(bool(meta),"Write failure");
  return 0;
}
catch(const std::exception& e){std::cerr<<"scan_vertex: "<<e.what()<<'\n';return 1;}
