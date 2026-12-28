#ifndef LFMC_MANIFEST_H
#define LFMC_MANIFEST_H

#include <map>
#include <string>

namespace lfmc
{
inline constexpr char expected_code[] = "59b481c90777ad4b75a680e6dfab63302df2a165a4e44ab2d29c5e4ad7c4065d";

std::map<std::string, int> planned_segments();

// argv[0] names this subcommand. The remaining arguments are the manifest options.
void verify_source_segment(const std::string& dir,const std::string& name,int id);
int manifest_main(int argc, char** argv);
}  // namespace lfmc

#endif
