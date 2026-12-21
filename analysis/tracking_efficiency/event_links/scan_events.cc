// Whole-sample companion check. Denominator = events with at least one recorded charged pair.
// Do not interpret the all-recorded sample as the accepted-prompt sample or as jet-cone counts.
#include "event_rows.h"
namespace eventlinks {
struct Cell{
 count n=0,empty=0,multi=0,multi_empty=0,daughters=0,positive=0;
 void add(const Event& ev){
   ++n;bool z=ev.nlinks==0;empty+=z;
   daughters+=ev.linked.size();positive+=ev.nlinks;
   if(ev.linked.size()>=4){++multi;multi_empty+=z;}
 }
 void show(std::ostream& out)const{
   out<<n<<','<<empty<<','<<multi<<','<<multi_empty<<','<<daughters<<','<<positive<<',';
   if(n)out<<double(empty)/n;
   out<<',';
   if(multi)out<<double(multi_empty)/multi;
   out<<'\n';
 }
};
void run(const fs::path& base,const string& sample,const string& tag,const fs::path& output) {
 Rows data(resolve(base,sample,tag),sample);
 map<string,map<int,Cell>> stats;
 std::ofstream d(output/(sample+"_event_audit.csv"));
 d.exceptions(std::ios::failbit|std::ios::badbit);
 d<<std::setprecision(12)<<"sample,group,index,events,no_link,multi,no_link_multi,daughters,linked_daughters,f0,f0_multi\n";
 count in=0;
 while(data.index.more()){
   data.load(); in+=data.events;
   Cell s;
   int i=0;
   for(auto& [ev,x]:data.e){
     s.add(x);
     stats["all"][0].add(x);
     stats["n_mothers"][int(x.linked.size()/2)].add(x);
     stats["event_id"][ev].add(x);
     stats["daughter_row_mod5"][x.first%5].add(x);
     stats["event_mod5"][ev%5].add(x);
     stats["event_mod16"][ev%16].add(x);
     stats["segment_mod5"][data.id%5].add(x);
     stats["within_segment_mod5"][i++%5].add(x);
     stats["event_block100"][ev/100].add(x);
     stats["segment_block100"][data.id/100].add(x);
   }
   d<<sample<<",segment,"<<data.id<<',';s.show(d);
   if(data.index.n%2000==0)std::cout<<sample<<" segments "<<data.index.n<<std::endl;
 }
 check(!data.rows.more(),"Leftover tracks");
 for(auto& [name,v]:stats)for(auto& [g,c]:v){
   d<<sample<<','<<name<<','<<g<<','; c.show(d);
   if(name=="all"||name=="event_mod5"||name=="segment_mod5"||name=="event_block100"|| (name=="n_mothers"&&g<=6)){
    std::cout<<sample<<','<<name<<','<<g<<',';c.show(std::cout);
   }
 }
 d.close();std::cout<<sample<<",input,"<<in<<std::endl;
}
}
int main(int argc,char**argv)try{
 if(argc<5)throw std::runtime_error("usage scan_events INPUT TAG OUTPUT SAMPLE ...");
 for(int i=4;i<argc;++i)eventlinks::run(argv[1],argv[i],argv[2],argv[3]);
 return 0;
}catch(const std::exception& e){std::cerr<<e.what()<<'\n';return 1;}

