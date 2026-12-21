#pragma once
#include "../mc/reader.h"
#include <cstdlib>
#include <stdexcept>
#include <string>

namespace lfmc
{
inline std::string species(int pdg)
{
  switch (pdg)
  {
    case 310: return "Kshort";
    case 3122: return "Lambda";
    case -3122: return "LambdaBar";
    default: throw std::runtime_error("Unexpected V0 PDG " + std::to_string(pdg));
  }
}

inline std::string origin(const Mother &m)
{
  const bool primary = m.primary_id != 0 && m.id == m.primary_id;
  if (m.pdg == 310)
  {
    const bool k0 = std::abs(m.parent_pdg) == 311 && m.parent_id != 0 && m.parent_id == m.primary_id;
    return primary || k0 ? "Primary" : "Other";
  }
  // A generator decay can make Lambda itself the G4 primary.
  // A Xi transported into Geant4 can reach it through intermediate daughters.
  if (m.xi_origin == 2 || m.xi_origin == 3)
  {
    if (!primary && !m.xi_root) return "Unknown";
    return m.xi_origin == 2 ? "XiCharged" : "XiNeutral";
  }
  if (m.xi_origin != 1) return "Unknown";
  return primary ? "Primary" : "Other";
}
}
