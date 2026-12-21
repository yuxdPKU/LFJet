#include "../include/lfjet_csv.h"
#include <filesystem>
#include <set>
#include <iostream>
namespace fs=std::filesystem;
using namespace lfmc;
int main(int argc,char** argv)try{
 if(argc!=2)return 2;
 const fs::path root=fs::absolute(argv[1]),dest=root/"tables";
 const Fields required{"species","region","jet","bin","pt_low","pt_high","fit_ok","fit_state","N_signal","N_signal_error"};
 std::vector<Row> output;
 std::set<std::string> keys;
 for(std::string channel:{"Kshort","Lambda"}) for(bool inc:{false,true}){
  const fs::path path=inc?root.parent_path()/"data_fits"/(channel+"_Inclusive"):root/"fit"/(channel+"_PC");
  const auto rows=read_csv((path/"extra_data_fits.csv").string(),required);
  if(rows.size()!=(channel=="Kshort"?8u:16u)*(inc?1u:4u)) throw std::runtime_error("Incomplete data fit "+path.string());
  for(const auto& r:rows){
   const auto& s=r.at("species");const auto& j=r.at("jet");const auto& k=r.at("region");
   if((channel=="Kshort"?s!="Kshort":s!="Lambda"&&s!="LambdaBar")||
      (inc? (k!="Inclusive"||j!="all") : ((k!="PC+"&&k!="PC-")||(j!="pt5_inf"&&j!="pt10_inf")))||
      as_int(r.at("bin"))<0 || as_int(r.at("bin"))>=8 ||
      !keys.emplace(s+"_"+j+"_"+k+"_"+r.at("bin")).second)
      throw std::runtime_error("Mismatched data fit "+path.string());
   output.push_back(r);
  }
 }
 write_csv((dest/"extra_data_fits.csv").string(),required,output);
 std::cout<<"Validated "<<output.size()<<" extra bins\n";
}catch(const std::exception&e){std::cerr<<e.what()<<std::endl;return 1;}
