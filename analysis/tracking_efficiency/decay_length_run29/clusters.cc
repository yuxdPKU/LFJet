// The original standalone cluster-count entry point for the same MB selection.
#include "mb_scan.h"

int main(int argc,char **argv)
try {
  if(argc!=4)throw std::runtime_error("clusters MERGED_DIR SEGMENT_COUNT OUTPUT_CSV");
  lftrack::scan(argv[1],std::stoi(argv[2]),"",argv[3]);
  return 0;
} catch(const std::exception &e){std::cerr<<"clusters: "<<e.what()<<std::endl;return 1;}
