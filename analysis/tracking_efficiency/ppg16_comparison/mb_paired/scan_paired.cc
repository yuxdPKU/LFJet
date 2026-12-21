#include "base.h"
namespace lftrack{
struct Row{int id;string mark,input;long long nv,nl;};
template<class T>void put(string &s,T val){s.append(reinterpret_cast<const char*>(&val),sizeof(val));}
struct Source{
 TFile truth,match;
 Vec<int> tids,pdgs;
 Vec<float> dx,dy,dz,je,jpt,jeta,jphi;
 double z=0,birth[3]{};
 bool has=false,present=false,matched=false,target=false,valid=false;int tid=0;short bc=0;unsigned mv=0,it=0,rid=0;float weight=0;
 int run=0,id=0,ev=0;
 lfmc::Mother m{};
 Tree j,v,l;
 Source(const fs::path&g,const fs::path&t):truth(g.c_str(),"READ"),match(t.c_str(),"READ"),j(truth,"truth_jet"),v(truth,"truth_v0"),l(match,"TrackTruthMatches"){
   check_file(truth);check_file(match);
   for(auto a:{&j,&v,&l}){a->field("run",&run);a->field("segment",&id);a->field("event",&ev);}
   j.field("truth_pv_z",&z);j.field("has_truth_pv",&has);j.field("truth_jet_r04_present",&present);
   je.bind(j,"truth_jet_r04_e");jpt.bind(j,"truth_jet_r04_pt");jeta.bind(j,"truth_jet_r04_eta");jphi.bind(j,"truth_jet_r04_phi");
   v.field("g4_mother_id",&m.id);v.field("g4_mother_pdg",&m.pdg);v.field("g4_primary_id",&m.primary_id);v.field("g4_parent_id",&m.parent_id);v.field("g4_parent_pdg",&m.parent_pdg);
   v.field("xi_origin",&m.xi_origin);v.field("g4_mother_px",&m.px);v.field("g4_mother_py",&m.py);v.field("g4_mother_pz",&m.pz);v.field("g4_mother_e",&m.e);
   v.field("g4_production_vertex_xyz",birth,3);v.field("g4_target_decay",&target);
   tids.bind(v,"g4_daughter_ids");pdgs.bind(v,"g4_daughter_pdgs");dx.bind(v,"g4_daughter_px");dy.bind(v,"g4_daughter_py");dz.bind(v,"g4_daughter_pz");
   l.field("truth_track_id",&tid);l.field("reco_track_id",&rid);l.field("match_weight",&weight);l.field("has_reco_match",&matched);
   l.field("nMVTX",&mv);l.field("nINTT",&it);l.field("bunch_crossing",&bc);l.field("bunch_crossing_valid",&valid);
 }
 void assert_index(const vector<Row>&rows,Tree& tree,TFile&file,const string&name){
  require(string(get<TNamed>(file,"LFJetCode")->GetTitle())==lfmc::expected_code&&string(get<TNamed>(file,"LFJetSample")->GetTitle())=="MB","provenance");
  auto *idx=get<TTree>(file,"LFJetSegments");require(idx->GetEntries()==20000,"full MB segment index");
  require(!idx->SetBranchAddress("segment",&id),"segment");int ne=0;Long64_t first=0,count=0,next=0;
  require(!idx->SetBranchAddress("events",&ne)&&!idx->SetBranchAddress(("first_"+name).c_str(),&first)&&!idx->SetBranchAddress(("count_"+name).c_str(),&count),"index fields");
  for(const auto&r:rows){
   require(idx->GetEntry(r.id)>0&&ne==1000&&id==r.id&&first==next&&count==(name=="truth_jet"?1000:name=="truth_v0"?r.nv:r.nl),"wrong merged index");
   next+=count;
  }
  idx->ResetBranchAddresses();require(tree.n>=next,"truncated merged");
 }
 void segment(const Row&r,std::ostream& dest){
  std::map<int,Event> all;
  string identity;identity.reserve(140000);put(identity,r.id);
  int sliced=0;
  for(int i=0;i<1000;i++){
   j.next();
   require(run==28&&id==r.id&&ev==i+1&&present&&has&&std::isfinite(z),"truth event mismatch");
   vector<lfmc::JetInput> jets;double leading=0;
   int n=jpt.data.size();
   require(je.data.size()==jpt.data.size()&&jphi.data.size()==je.data.size()&&jeta.data.size()==je.data.size(),"jet vectors");
   put(identity,ev);put(identity,z);put(identity,n);
   for(int a=0;a<n;a++){
     auto p=jpt.data[a];require(std::isfinite(p)&&p>=0,"jet pt");
     jets.push_back({je.data[a],p,jeta.data[a],jphi.data[a],p});leading=std::max(leading,double(p));
     for(float w:{je.data[a],p,jeta.data[a],jphi.data[a]})put(identity,w);
   }
   all.emplace(ev,Event{z,leading<7,lfmc::reference(jets),{},{}});
   sliced+=leading<7;
  }
  for(long long k=0;k<r.nl;k++){
   l.next();require(run==28&&id==r.id,"link keys");
   auto [itlink,fresh]=all.at(ev).links.try_emplace(tid);
   if(!matched){require(fresh&&weight==0&&rid==std::numeric_limits<unsigned>::max(),"bad placeholder");continue;}
   auto&vec=itlink->second;require((fresh||!vec.empty())&&std::isfinite(weight)&&weight>=0&&rid!=std::numeric_limits<unsigned>::max(),"bad links");
   for(const auto&u:vec)require(u.rid!=rid,"duplicate link");
   vec.push_back({rid,weight,mv>0,it>0,valid,bc});
  }
  std::map<std::pair<int,int>,std::pair<string,string>> records;
  for(long long k=0;k<r.nv;k++){
   v.next();require(run==28&&id==r.id&&target,"mother identity");
   auto &e=all.at(ev);
   for(int a=0;a<2;a++)m.d[a]={tids.at(a),pdgs.at(a),dx.at(a),dy.at(a),dz.at(a),0};
   if(m.d[0].id>m.d[1].id)std::swap(m.d[0],m.d[1]);
   const int h=m.pdg==310?0:m.pdg==3122?1:m.pdg==-3122?2:-1;
   require(h>=0&&m.d[0].id!=m.d[1].id&&e.mids.insert(m.id).second,"bad channel");
   int pos=h==1?2212:211,neg=h==2?-2212:-211;
   require((m.d[0].pdg==pos&&m.d[1].pdg==neg)||(m.d[1].pdg==pos&&m.d[0].pdg==neg),"daughter pdg");
   auto &rec=records[{ev,m.id}];string&raw=rec.first;
   for(int val:{ev,m.id,m.primary_id,m.pdg,m.parent_id,m.parent_pdg,m.xi_origin})put(raw,val);
   for(double d:{m.px,m.py,m.pz,m.e,birth[2]})put(raw,d);
   for(const auto &daughter:m.d){put(raw,daughter.id);put(raw,daughter.pdg);put(raw,daughter.px);put(raw,daughter.py);put(raw,daughter.pz);}
   Flags f(e.links.at(m.d[0].id),e.links.at(m.d[1].id));
   const bool primary=m.id==m.primary_id||(h==0&&m.parent_id!=0&&m.parent_id==m.primary_id&&std::abs(m.parent_pdg)==311);
   double pt=std::hypot(m.px,m.py);
   if(!primary||pt<.5||pt>=5)continue;
   require(m.e>std::abs(m.pz),"invalid y");
   double y=std::atanh(m.pz/m.e);double eta=lfmc::pseudorapidity(m.px,m.py,m.pz);
   float dr=0;
   bool jc=lfmc::cone(e.ref,eta,std::atan2(m.py,m.px),dr)==lfmc::JC;
   const bool prompt=lfmc::origin(m)=="Primary",acc=lfmc::accepted(m,0);
   int lfbin=lambda_ks_jet::v0_pt_bin(pt);
   const bool lf=prompt&&std::abs(eta)<1.1&&lfbin>=0;
   const bool pp=std::abs(y)<1&&pt<4;
   if(!lf&&!pp)continue;
   const int fine=pp?int(std::upper_bound(bins.begin(),bins.end(),pt)-bins.begin()-1):0;
   const int coarsebin=pp?int(std::upper_bound(coarse.begin(),coarse.end(),pt)-coarse.begin()-1):0;
   const int zbin=std::abs(e.z)<10?0:std::abs(e.z)<20?1:2;
   const int codes=h|(zbin<<2)|(lf<<4)|(pp<<5)|(jc<<6)|(e.slice<<7)|(acc<<8)|(prompt<<9)|((lf?lfbin:0)<<10)|(fine<<13)|(coarsebin<<17);
   const int fits=f.bare|(f.pair<<1)|(f.anySi<<2)|(f.mvtx<<3)|(f.both<<4)|(f.bothBC0<<5)|(f.sameBC<<6);
   std::ostringstream buf;buf<<std::hex<<std::setw(5)<<std::setfill('0')<<codes<<std::setw(2)<<fits;rec.second=buf.str();
  }
  string states;for(const auto &[k,rec]:records){identity+=rec.first;states+=rec.second;}
  dest<<r.id<<'\t'<<r.mark<<'\t'<<r.input<<'\t'<<lfmc::sha256(identity)<<'\t'<<sliced<<'\t'<<r.nv<<'\t'<<r.nl<<'\t'<<(states.empty()?"-":states)<<'\n';
 }
};
}
int main(int argc,char**argv)
try{
 using namespace lftrack;
 if(argc!=5)throw std::runtime_error("scan_paired merged|flat sample_dir manifest.tsv output.tsv");
 string mode=argv[1];fs::path d=argv[2];
 std::ifstream in(argv[3]);vector<Row> rows;Row r{};int last=-1;
 while(in>>r.id>>r.mark>>r.input>>r.nv>>r.nl){
  require(r.id>last&&r.id<10000&&r.nv>=0 && r.nl>=0,"bad manifest");last=r.id;rows.push_back(r);
 }
 require(in.eof()&&!rows.empty()&&!fs::exists(argv[4]),"invalid input or output");
 std::ofstream out(argv[4]);out.exceptions(std::ios::badbit|std::ios::failbit);
 if(mode=="merged"){
  require(rows.size()==10000&&d.filename()=="MB","merged path restricted to old MB");
  auto dir=d/"merge/final_20261215";
  Source src(dir/"all_mctruth_28.root",dir/"all_mc_track_match_28.root");
  src.assert_index(rows,src.j,src.truth,"truth_jet");src.assert_index(rows,src.v,src.truth,"truth_v0");src.assert_index(rows,src.l,src.match,"TrackTruthMatches");
  for(const auto &item:rows){src.segment(item,out);if(item.id%500==499){out.flush();std::cout<<"validated "<<item.id+1<<std::endl;}}
 }else if(mode=="flat"){
  for(const auto &item:rows){
   auto file=[&](const string&c){return d/c/("outputKFParticle_"+c+"_00000028_"+std::to_string(100000+item.id).substr(1)+"_00000.root");};
   Source s(file("mctruth"),file("mc_track_match"));require(s.j.n==1000&&s.v.n==item.nv&&s.l.n==item.nl,"flat entries");
   s.segment(item,out);
  }
 }else throw std::runtime_error("unknown scan mode");
 out.close();return 0;
}catch(const std::exception &e){std::cerr<<e.what()<<'\n';return 1;}
