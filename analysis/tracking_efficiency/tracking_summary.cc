// Produce small review tables for each region. Coarse groups help compare pT at
// fixed transverse radius. These choices do not affect A, M, or the correction.
#include "pair_diagnostics.h"
namespace lftrack
{
struct CellTotals
{
  double a=0,m=0,a2=0,m2=0;
  void add(const lfmc::Fields &v,size_t off){
    a+=std::stod(v.at(off));
    m+=std::stod(v.at(off+6));
    a2+=std::stod(v.at(off+8));
    m2+=std::stod(v.at(off+9));
  }
};
string ratio(double num,double den) { return den>0?lfmc::number(num/den):""; }
string labels(const lfmc::Fields& v,size_t n){
  string k=v.at(0);
  for(size_t j=1;j<n;++j)k+=","+v.at(j);
  return k;
}
void summary(const fs::path& dir)
{
  std::ifstream d(dir/"diagnostics.csv");
  std::ifstream z(dir/"pt_radius.csv");
  std::ofstream review(dir/"pair_summary.csv"),focus(dir/"lambda_low_pt.csv"),coarse(dir/"kinematics.csv");
  for(auto *s:{&review,&focus,&coarse}){
    s->exceptions(std::ios::failbit|std::ios::badbit);*s<<std::setprecision(17);
  }
  const string key="sample,species,region,jet,bin,";
  review<<key<<fields<<",efficiency,neff_A,neff_M,first_any_over_A,second_any_over_A,no_link_share_of_loss,weak_share_of_loss\n";
  coarse<<key<<"profile,lo,hi,A,M,efficiency,neff_A,neff_M\n";
  lfmc::Fields v;
  require(lfmc::read_record(d,v) && v.size()==18,"Expected diagnostics.csv");
  focus<<labels(v,18)<<",pair_fraction,neff_A,neff_M\n";
  std::map<string,CellTotals> agg;
  auto add=[&](const string &tag,const vector<double>& edges,double x,size_t offset){
    auto k=idx(edges,x);
    std::ostringstream prefix;
    prefix<<labels(v,5)<<','<<tag<<','<<edges[k]<<','<<edges[k+1];
    agg[prefix.str()].add(v,offset);
  };
  const vector<double> radius{0,4,10,1e9},mom{0,.1,.15,.2,1e9};
  while(lfmc::read_record(d,v)){
    require(v.size()==18,"Bad table width");
    const auto &axis=v[5];
    CellTotals c;c.add(v,8);
    const auto eff=ratio(c.m,c.a),na=ratio(c.a*c.a,c.a2),nm=ratio(c.m*c.m,c.m2);
    if(axis=="total"){
      const auto none=std::stod(v[9]),first=std::stod(v[10]),second=std::stod(v[11]),weak=std::stod(v[13]);
      require(std::stod(v[15])==0,"Missing truth link rows");
      review<<labels(v,5)<<','<<v[8];
      for(size_t i=9;i<18;i++)review<<','<<v[i];
      review<<','<<eff<<','<<na<<','<<nm<<','<<ratio(c.a-none-second,c.a)<<','<<ratio(c.a-none-first,c.a)
            <<','<<ratio(none,c.a-c.m)<<','<<ratio(weak,c.a-c.m)<<'\n';
    }
    if(v[1]=="Lambda" && v[2]=="JC" && v[3]=="pt5_inf" && v[4]=="0")
      focus<<labels(v,18)<<','<<eff<<','<<na<<','<<nm<<'\n';
    if(axis=="second_pt")add("second_pt",mom,std::stod(v[6]),8);
    if(axis=="radius")add("radius",radius,std::stod(v[6]),8);
  }
  require(lfmc::read_record(z,v) && v.size()==19,"Expected pt_radius.csv");
  while(lfmc::read_record(z,v)){
    require(v.size()==19,"Bad joint width");
    const double r=std::stod(v[7]);
    const string suffix=r<4?"lt4":r<10?"4to10":"ge10";
    add("second_pt_R_"+suffix,mom,std::stod(v[5]),9);
  }
  for(const auto &[k,c]:agg)
    coarse<<k<<','<<c.a<<','<<c.m<<','<<ratio(c.m,c.a)<<','<<ratio(c.a*c.a,c.a2)<<','<<ratio(c.m*c.m,c.m2)<<'\n';
  review.close();focus.close();coarse.close();
}
}
int main(int argc,char**argv)
try
{
  if(argc!=2)throw std::runtime_error("tracking_summary OUTPUT");
  lftrack::summary(argv[1]);return 0;
}
catch(const std::exception& e){std::cerr<<e.what()<<'\n';return 1;}
