// Event-level truth-reco link coverage conditional on the original V2 acceptance denominator.
#include "event_rows.h"
#include "../pair_diagnostics.h"

namespace eventlinks{
struct Target {int pdg,bin,linked; bool jc,pass;};
struct Counters{
 // Indexed by target (empty,any) then by companion (none present,empty,any).
 count x[2][3]{},success=0;
 void fill(const Target& t,int companions,int linked){
   check(companions>=0&&linked>=0&&linked<=2*companions,"Inconsistent partner count");
   ++x[t.linked>0][companions==0?0:linked==0?1:2];
   success+=t.pass;
 }
 void row(std::ostream& out) const {
   for(int a=0;a<2;++a)for(int b=0;b<3;++b)out<<','<<x[a][b];
   out<<','<<success<<'\n';
 }
};
struct Audit{
 lftrack::Sample s;
 Rows raw;
 std::map<string,Counters> rows;
 count inputs=0,kept=0,mothers=0;
 int lastseg=-1,current_event=-1,in_segment=0;
 vector<Target> targets;
 std::set<int> used_ids;
 Audit(const lftrack::Sample &sample,const fs::path& base,const string& tag):s(sample),raw(resolve(base,sample.name,tag),sample.name){}
 void accept(const lfmc::MatchedV0& v,const Event& ctx){
   auto m=lfmc::unpack(v);
   if(lfmc::origin(m)!="Primary"|| !lfmc::accepted(m,0))return;
   const int b=lambda_ks_jet::v0_pt_bin(std::hypot(m.px,m.py));
   if(b<0||!(std::abs(lfmc::pseudorapidity(m.px,m.py,m.pz))<lambda_ks_jet::v0_eta_acceptance))return;
   for(const auto& d:m.d)check(used_ids.insert(d.id).second,"Duplicate accepted daughter in event");
   int n=ctx.linked.at(m.d[0].id)+ctx.linked.at(m.d[1].id);
   check(v.covered && (!v.pair || n==2),"Inconsistent V2 links");
   targets.push_back({m.pdg,b,n,v.truth_region==lfmc::JC,v.pair});
 }
 void record(const Event& ctx,int ev){
   if(targets.empty())return;
   const int other_all=ctx.linked.size()/2-1,other_accepted=targets.size()-1;
   int nalink=0;
   for(const auto &t:targets)nalink+=t.linked;
   for(const auto &t:targets){
     auto group=[&](const string& k){
       rows[k+",all_recorded"].fill(t,other_all,ctx.nlinks-t.linked);
       rows[k+",other_accepted"].fill(t,other_accepted,nalink-t.linked);
       if(other_accepted==1)rows[k+",exactly_two_accepted"].fill(t,other_accepted,nalink-t.linked);
     };
     ++mothers;
     group("accepted,any,all");
     group("event_mod5,any,"+std::to_string(ev%5));
     group("event_block100,any,"+std::to_string(ev/100));
     const auto name=lfmc::species(t.pdg);
     group("inclusive,"+name+",all");
     if(t.jc){
       group("JC,"+name+",all");
       group("JC,"+name+","+std::to_string(t.bin));
       group("JC,any,"+std::to_string(t.bin));
     }
   }
 }
 void run(const fs::path& path){
   TFile f(path.c_str(),"READ");
   check(string(get<TNamed>(f,"lfmc_match_selection").GetTitle())=="eta11-leading-v1" &&
     get<TNamed>(f,"lfmc_match_sample").GetTitle()==s.name &&
     string(get<TNamed>(f,"lfmc_match_digest").GetTitle())==lfmc::expected_code &&
     get<TParameter<double>>(f,"lfmc_match_min_weight").GetVal()==15,"Mismatched sample");
   int run,seg,ev,r2,s2,e2;
   unsigned n;
   double lead;
   lfmc::MatchedV0 v;
   Stream events(f,"match_events"),mother(f,"matched_v0");
   events.bind("run",&run); events.bind("segment",&seg); events.bind("event",&ev);
   events.bind("lead_truth_pt",&lead);events.bind("n_matched_v0",&n);
   mother.bind("run",&r2);mother.bind("segment",&s2);mother.bind("event",&e2);
#define F(k) mother.bind(#k,&v.k)
   F(mother_id);F(pdg);F(primary_id);F(parent_id);F(parent_pdg);F(xi_origin);F(xi_root);
   F(covered);F(pair);F(px);F(py);F(pz);F(truth_region);
#undef F
#define F(k) mother.bind(#k,v.k)
   F(daughter_id);F(daughter_pdg);F(daughter_px);F(daughter_py);F(daughter_pz);
#undef F
   while(events.more()){
    events.read();
    if(seg!=lastseg){
      check(seg>lastseg&&(lastseg<0||in_segment==1000),"Wrong segment");
      raw.load();check(raw.id==seg,"Segment mismatch");
      in_segment=0;lastseg=seg;current_event=-1;
    }
    check(run==28&&ev>current_event&&std::isfinite(lead),"Bad event");
    current_event=ev;++inputs;++in_segment;
    const bool use=lead>=s.lo&&lead<s.hi;
    kept+=use;
    if(!n)continue;
    targets.clear();used_ids.clear();
    for(unsigned i=0;i<n;++i){
     mother.read();
     check(r2==run&&s2==seg&&e2==ev,"Mismatched parent");
     if(use)accept(v,raw.e.at(ev));
    }
    if(use)record(raw.e.at(ev),ev);
   }
   check(!mother.more()&&in_segment==1000,"Partial block");
   std::cout<<s.name<<" "<<inputs<<" events and "<<mothers<<" accepted parents"<<std::endl;
 }
 void save(const fs::path& dir){
   check(inputs==s.input&&kept==s.kept&&!raw.index.more()&&!raw.rows.more(),"Exposure mismatch");
   std::ofstream out(dir/(s.name+"_accepted.csv"));
   out.exceptions(std::ios::badbit|std::ios::failbit);
   out<<"sample,group,species,bin,comparison,empty_alone,empty_other_empty,empty_other_linked,linked_alone,linked_other_empty,linked_other_linked,M\n";
   for(const auto& [key,c]:rows){
     out<<s.name<<','<<key;c.row(out);
     if(key.find("accepted,")==0||key.find("JC,Lambda,0,")==0||key.find("JC,any,0,")==0||(key.find("event_mod5,")==0&&key.find("all_recorded")!=string::npos)){
       std::cout<<s.name<<','<<key;c.row(std::cout);
     }
   }
   out.close();
 }
};
}
int main(int argc,char**argv)try{
 using namespace eventlinks;
 if(argc!=5)throw std::runtime_error("usage scan_accepted BASE TAG OUTPUT SAMPLE");
 const fs::path base=argv[1],snap=std::getenv("LFJET_EVENT_SNAP");
 const string tag=argv[2],sample=argv[4];
 auto samples=lftrack::read_weights(snap/"tables/weights.csv");
 auto it=std::find_if(samples.begin(),samples.end(),[&](const auto& s){return s.name==sample;});
 check(it!=samples.end(),"Unknown sample");
 Audit data(*it,base,tag);
 vector<fs::path> paths;
 for(auto &p:fs::directory_iterator(base/sample/"match"/(tag+"_eta11"))){
   auto n=p.path().filename().string();
   if(n.size()==26&&n.substr(0,8)=="matched_"&&n.substr(21)==".root")paths.push_back(p.path());
 }
 std::sort(paths.begin(),paths.end());
 for(auto& p:paths)data.run(p);
 data.save(argv[3]);return 0;
}catch(const std::exception&e){std::cerr<<e.what()<<'\n';return 1;}
