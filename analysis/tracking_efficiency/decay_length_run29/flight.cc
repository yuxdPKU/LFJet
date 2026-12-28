// Inclusive Run 29 MB. Supply the optional fourth path for both tables in one pass.
#include "mb_scan.h"

int main(int argc,char **argv)
try {
  if(argc!=4 && argc!=5)throw std::runtime_error("flight MERGED_DIR SEGMENT_COUNT OUTPUT_CSV [CLUSTER_CSV]");
  lftrack::scan(argv[1],std::stoi(argv[2]),argv[3],argc==5?argv[4]:"");
  return 0;
} catch(const std::exception &e){std::cerr<<"flight: "<<e.what()<<std::endl;return 1;}
