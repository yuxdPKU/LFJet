#ifndef LFMC_MANIFEST_H
#define LFMC_MANIFEST_H

#include <map>
#include <string>

namespace lfmc
{
inline constexpr char expected_code[] = "6799e17e6529a4d11d9bc180263f53a74f3247fdfe9cd3c0f0eca0a60120c79e";

std::map<std::string, int> planned_segments();

// argv[0] names this subcommand. The remaining arguments are the manifest options.
void verify_source_segment(const std::string& dir,const std::string& name,int id);
int manifest_main(int argc, char** argv);
}  // namespace lfmc

#endif
