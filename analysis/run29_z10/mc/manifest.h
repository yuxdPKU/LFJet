#ifndef LFMC_MANIFEST_H
#define LFMC_MANIFEST_H

#include <map>
#include <string>

namespace lfmc
{
inline constexpr char expected_code[] = "53c5eec1e492af046b349c659c46caf61bda0fc71080239500bd79326f5c9ad0";

std::map<std::string, int> planned_segments();

// argv[0] names this subcommand. The remaining arguments are the manifest options.
void verify_source_segment(const std::string& dir,const std::string& name,int id);
int manifest_main(int argc, char** argv);
}  // namespace lfmc

#endif
