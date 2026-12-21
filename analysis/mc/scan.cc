#include "analysis.h"
#include <iostream>
#include <iomanip>
#include <fstream>
#include <sstream>

// Optional low-level segment reader. The offline driver normally calls analyze() in-process.
int main(int argc, char **argv)
{
  using namespace lfmc;
  if (argc != 3) { std::cerr << "usage: scan min_weight daughter_pt < planned_segments.tsv\n"; return 2; }
  string line;
  try
  {
    std::map<string,Counts> counters;
    while (std::getline(std::cin,line))
    {
      std::istringstream input(line);
      string sample,seg,size,dir,version,lo,hi,cap;
      for (auto *field : {&sample,&seg,&size,&dir,&version,&lo,&hi,&cap})
        if (!std::getline(input,*field,'\t') || field->empty()) throw std::runtime_error("bad input");
      const int id = std::stoi(seg), events = std::stoi(size);
      Cuts cuts{std::stod(lo),std::stod(hi),std::stod(cap),std::stod(argv[1]),std::stod(argv[2])};
      auto &n = counters[sample + (id%2 ? ",test," : ",train,")];
      const auto batch = read_segment(dir,id,events);
      if (int(batch.size()) != events) throw std::runtime_error("input count mismatch");
      for (const auto &item : batch) analyze(n,item.second,cuts);
    }
    if (counters.empty()) throw std::runtime_error("empty input");
    std::cout << "edges" << std::setprecision(12);
    for (auto x : lambda_ks_jet::v0_pt_edges) std::cout << ',' << x;
    std::cout << '\n';
    for (const auto &[prefix,counts] : counters)
      for (const auto &[key,value] : counts) std::cout << prefix << key << ',' << value << '\n';
    return std::cout.good() ? 0 : 1;
  }
  catch (const std::exception &e)
  {
    std::cerr << "scan failed at " << line << " (" << e.what() << ")\n";
    return 1;
  }
}
