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
struct Event { double z; bool slice; std::map<int,vector<Link>> links; std::set<int> mids;};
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
struct Count {
  long long D=0,M=0,Any=0,V=0,B=0,S=0,C=0,NoW=0,A=0,MA=0;
  void fill(const Flags& g,bool acc){
    ++D;NoW+=g.bare; M+=g.pair; Any+=g.anySi; V+=g.mvtx; B+=g.both; S+=g.sameBC; C+=g.bothBC0;A+=acc;MA+=acc&&g.pair;
  }
};
const vector<double> bins{.5,.6,.7,.8,.9,1.,1.1,1.2,1.3,1.4,1.5,1.8,2.1,2.4,2.7,3.,4.};
const vector<double> lf{.5,.8,1.1,1.4,1.8,2.2,3.,4.,5.};
const vector<double> coarse{.5,.8,1.1,1.4,1.8,2.2,3.,4.};
const vector<string> names{"Kshort","Lambda","LambdaBar","LambdaBoth"};
const vector<string> selections{"section41_y1","section41_prompt_y1","source_truth_y05_z10","lfjet_mb","lfjet_mb_slice","invenio_y1","invenio_prompt_y1","invenio_y05_z10"};
const vector<string> ranges{"all","absz_lt10","absz_lt20","absz_ge20"};
using Bin=std::array<Count,17>;
Bin counters[8][4][4]{};
void fill(int sel,int sp,int ib,double z,const Flags& g,bool acc){
  auto add=[&](int p){
    auto inc=[&](int b){ auto &c=counters[sel][p][b]; c[ib].fill(g,acc); c[16].fill(g,acc); };
    inc(0);if(std::abs(z)<10)inc(1);inc(std::abs(z)<20?2:3);
  };
  add(sp); if(sp)add(3);
}
void write(const fs::path& path){
  std::ofstream o(path);
  o.exceptions(std::ios::badbit|std::ios::failbit);
  o<<"selection,species,pvz,bin,low,high,D,pair_any_weight,M,anySi,MVTX,bothSi,MVTX_sameBC,bothSi_BC0,A,M_in_A,pair_over_D,anySi_over_D,MVTX_over_D,bothSi_over_D,MVTX_sameBC_over_D,bothSi_BC0_over_D,M_in_A_over_A\n";
  for(int s=0;s<8;s++)for(int h=0;h<4;h++)for(int z=0;z<4;z++)for(int b=0;b<=16;b++){
    auto &c=counters[s][h][z][b];
    auto &e=s>=5?coarse:s>=3?lf:bins;
    if(s==2 && b==0)continue;
    if(b!=16 && b+1>=int(e.size()))continue;
    require(c.D>=c.NoW&&c.NoW>=c.M&&c.M>=c.Any&&c.Any>=c.V&&c.V>=c.B&&c.B>=c.C&&c.M>=c.MA&&c.A>=c.MA,"counters");
    if(z==0)require(c.D==counters[s][h][2][b].D+counters[s][h][3][b].D,"z consistency");
    o<<selections[s]<<','<<names[h]<<','<<ranges[z]<<','<<(b==16?-1:b)<<','<<(b==16?e[s==2?1:0]:e[b])<<','<<(s==2&&(b==16||b==15)?3.99999:b==16?e.back():e[b+1]);
    for(long long n:{c.D,c.NoW,c.M,c.Any,c.V,c.B,c.S,c.C,c.A,c.MA})o<<','<<n;
    auto ratio=[&](long long x,long long y){o<<',';if(y>0)o<<lfmc::number(double(x)/y);};
    for(long long n:{c.M,c.Any,c.V,c.B,c.S,c.C})ratio(n,c.D);
    ratio(c.MA,c.A);
    o<<'\n';
  }
  o.close();
}
void scan(const fs::path &folder,int count,const fs::path& output){
  Vec<int> tids,pdgs;Vec<float> dx,dy,dz;
  vector<float> leads;vector<float>* lp=&leads;
  double z=0,xyz[3]{};bool has=false,present=false;
  int id=0;bool matched=false,target=false,valid=false;short bc=0;unsigned mv=0,it=0,rid=0; float weight=0;
  lfmc::Mother m{};
  Channel j(folder/"all_mctruth_28.root","MB","truth_jet");
  Channel v(folder/"all_mctruth_28.root","MB","truth_v0");
  Channel l(folder/"all_mc_track_match_28.root","MB","TrackTruthMatches");
  require(j.index.n==20000 && l.index.n==j.index.n && v.index.n==j.index.n,"full MB exposure required");
  j.rows.field("truth_pv_z",&z);j.rows.field("has_truth_pv",&has);j.rows.field("truth_jet_r04_present",&present);
  j.rows.t->SetBranchStatus("truth_jet_r04_pt",1);
  require(j.rows.t->SetBranchAddress("truth_jet_r04_pt",&lp)==TTree::kMatch,"lead");
  j.rows.t->AddBranchToCache("truth_jet_r04_pt");
  auto &u=v.rows;
  u.field("g4_mother_id",&m.id);u.field("g4_mother_pdg",&m.pdg);u.field("g4_primary_id",&m.primary_id);
  u.field("g4_parent_id",&m.parent_id);u.field("g4_parent_pdg",&m.parent_pdg);u.field("xi_origin",&m.xi_origin);
  u.field("g4_mother_px",&m.px);u.field("g4_mother_py",&m.py);u.field("g4_mother_pz",&m.pz);u.field("g4_mother_e",&m.e);
  u.field("g4_production_vertex_xyz",xyz,3);u.field("g4_target_decay",&target);
  tids.bind(u,"g4_daughter_ids");pdgs.bind(u,"g4_daughter_pdgs");
  dx.bind(u,"g4_daughter_px");dy.bind(u,"g4_daughter_py");dz.bind(u,"g4_daughter_pz");
  auto &r=l.rows;
  r.field("truth_track_id",&id);r.field("reco_track_id",&rid);r.field("match_weight",&weight);
  r.field("has_reco_match",&matched);r.field("nMVTX",&mv);r.field("nINTT",&it);
  r.field("bunch_crossing",&bc);r.field("bunch_crossing_valid",&valid);
  long long input=0,kept=0;
  for(int s=0;s<count;s++){
    j.begin(s);v.begin(s);l.begin(s);require(j.count==1000,"event exposure");
    std::map<int,Event> ev;
    for(int k=0;k<j.count;k++){
      j.next();require(has && present && std::isfinite(z) && lp,"truth event fields");
      double pt=0;for(float p:*lp){require(std::isfinite(p)&&p>=0,"truth jet pt");pt=std::max(pt,double(p));}
      require(ev.emplace(j.event,Event{z,pt<7,{},{}}).second,"duplicate event");
      ++input;kept+=pt<7;
    }
    for(int k=0;k<l.count;k++){
      l.next();auto [p,fresh]=ev.at(l.event).links.try_emplace(id);
      if(!matched){require(fresh && weight==0 && rid==std::numeric_limits<unsigned>::max(),"bad placeholder");continue;}
      require((fresh || !p->second.empty()) && std::isfinite(weight) && weight>=0 && rid!=std::numeric_limits<unsigned>::max(),"bad link");
      for(const auto&q:p->second)require(q.rid!=rid,"duplicate link");
      p->second.push_back({rid,weight,mv>0,it>0,valid,bc});
    }
    for(int k=0;k<v.count;k++){
      v.next();auto &e=ev.at(v.event);require(target && e.mids.insert(m.id).second,"invalid or duplicate mother");
      const int h=m.pdg==310?0:m.pdg==3122?1:m.pdg==-3122?2:-1;
      require(h>=0 && tids.at(0)!=tids.at(1),"bad decay");
      for(int i=0;i<2;++i)m.d[i]={tids.at(i),pdgs.at(i),dx.at(i),dy.at(i),dz.at(i),0};
      const int first=h==0?211:h==1?2212:-2212,second=h==2?211:-211;
      require((m.d[0].pdg==first&&m.d[1].pdg==second)||(m.d[1].pdg==first&&m.d[0].pdg==second),"PDG mismatch");
      bool primary=m.id==m.primary_id||(h==0&&std::abs(m.parent_pdg)==311&&m.parent_id==m.primary_id&&m.parent_id!=0);
      if(!primary)continue;
      const double pt=std::hypot(m.px,m.py);
      if(!(pt>=.5 && pt<5))continue;
      require(m.e>std::abs(m.pz),"unphysical four-vector");
      const double y=std::atanh(m.pz/m.e);
      const Flags g(e.links.at(m.d[0].id),e.links.at(m.d[1].id));
      const bool acc=lfmc::accepted(m,0);
      // Here xi_root is immaterial: only G4 primary Lambda enters this point.
      const bool prompt=lfmc::origin(m)=="Primary";
      if(pt<4 && std::abs(y)<1){
        int ib=int(std::upper_bound(bins.begin(),bins.end(),pt)-bins.begin())-1;
        fill(0,h,ib,e.z,g,acc);
        int jbin=int(std::upper_bound(coarse.begin(),coarse.end(),pt)-coarse.begin())-1;
        fill(5,h,jbin,e.z,g,acc);
        if(prompt)fill(6,h,jbin,e.z,g,acc);
        if(std::abs(y)<=0.5 && std::abs(xyz[2])<=10)fill(7,h,jbin,e.z,g,acc);
        if(prompt)fill(1,h,ib,e.z,g,acc);
        if(std::abs(y)<=0.5 && std::abs(xyz[2])<=10 && pt>=.6 && pt<=3.99999)fill(2,h,ib,e.z,g,acc);
      }
      const int kpt=lambda_ks_jet::v0_pt_bin(pt);
      if(prompt && kpt>=0 && std::abs(lfmc::pseudorapidity(m.px,m.py,m.pz))<1.1){
        fill(3,h,kpt,e.z,g,acc);
        if(e.slice)fill(4,h,kpt,e.z,g,acc);
      }
    }
    if((s+1)%500==0||s==0)std::cout<<"processed "<<s+1<<" segments, "<<input<<" events, "<<kept<<" pass MB slice\n"<<std::flush;
  }
  require(input==1000LL*count,"exposure mismatch");
  if(count==20000){
    require(kept==19985534,"MB stitch check");
    for(auto*ch:{&j,&v,&l})require(ch->rows.pos==ch->rows.n,"incomplete rows");
  }
  write(output);
}
} // namespace
int main(int argc,char **argv)
try{
  if(argc!=4)throw std::runtime_error("compare_mb MERGED_DIR SEGMENT_COUNT OUTPUT_CSV");
  int n=std::stoi(argv[2]);if(n<1||n>20000||std::filesystem::exists(argv[3]))throw std::runtime_error("Bad extent or existing output");
  lftrack::scan(argv[1],n,argv[3]);return 0;
}catch(const std::exception &e){std::cerr<<"compare_mb: "<<e.what()<<std::endl;return 1;}

