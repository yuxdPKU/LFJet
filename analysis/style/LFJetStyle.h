#ifndef LFJET_STYLE_H
#define LFJET_STYLE_H
#include <TROOT.h>
#include <TStyle.h>
#include <filesystem>
#include <stdexcept>
#include <string>

namespace lfplot {
inline void init()
{
  gROOT->SetBatch(true);
  if (std::string(gStyle->GetName()) == "sPHENIX") return;
  if (gROOT->GetStyle("sPHENIX")) {
    gROOT->SetStyle("sPHENIX");
    gROOT->ForceStyle();
    return;
  }
  if (!gROOT->GetGlobalFunction("SetsPhenixStyle")) {
    namespace fs = std::filesystem;
    fs::path macro = fs::path(__FILE__).parent_path()/"sPhenixStyle.C";
    if (!fs::is_regular_file(macro)) {
      for (auto dir = fs::current_path(); !dir.empty(); dir = dir.parent_path()) {
        const auto candidate = dir/"style"/"sPhenixStyle.C";
        if (fs::is_regular_file(candidate)) { macro = candidate; break; }
        if (dir==dir.root_path()) break;
      }
    }
    if (!fs::is_regular_file(macro) ||
        gROOT->LoadMacro(fs::absolute(macro).c_str()) != 0)
      throw std::runtime_error("Cannot load "+macro.string());
  }
  gROOT->ProcessLine("SetsPhenixStyle();");
  if (std::string(gStyle->GetName()) != "sPHENIX")
    throw std::runtime_error("sPHENIX style unavailable");
}
}
#endif
