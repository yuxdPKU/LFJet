#ifndef LFMC_READER_H
#define LFMC_READER_H

#include "vertex_window.h"
#include <map>
#include <memory>
#include <string>
#include <unordered_map>
#include <vector>

namespace lfmc
{
struct JetInput
{
  float e, pt, eta, phi, raw_pt;
};

struct Link
{
  unsigned id;
  float weight;
  bool bc0, silicon;
};

struct Daughter
{
  int id, pdg;
  float px, py, pz, e;
};

struct Mother
{
  int id, pdg, parent_id, parent_pdg, primary_id, xi_origin;
  double px, py, pz, e;
  Daughter d[2];
  bool xi_root = false;
  double production_z = missing_z;
};

struct Candidate
{
  int pdg;
  unsigned id[2];
  int daughter_pdg[2];
  bool bc0, silicon;
  float pt, eta, phi, mass;
  float primary_vertex_z = missing_z;
};

struct Event
{
  int event = -1;
  bool has_reco_jets = false;
  std::vector<JetInput> truth_jets, reco_jets;
  std::vector<Mother> mothers;
  std::unordered_map<int, std::vector<Link>> links;
  std::vector<Candidate> candidates;
  std::map<std::string, int> truth_qa;
};

// The truth-jet tree defines the event list. A missing reco jet row leaves its
// event in the list; has_reco_jets marks presence of the row, even if empty.
// A daughter with an explicit unmatched row has an empty entry in links.
// Pass a negative expected_events to skip checking the truth event count.
std::map<int, Event> read_segment(const std::string& dir, int segment, int expected_events);

// The five merged ROOT files stay open for the lifetime of the reader.
class MergedReader
{
 public:
  MergedReader(const std::string& merge_dir, const std::string& sample, const std::string& digest);
  ~MergedReader();
  int segments() const;
  const std::vector<int>& segment_ids() const;
  std::map<int, Event> read(int segment, int expected_events);

 private:
  struct Impl;
  std::unique_ptr<Impl> m_impl;
};
}  // namespace lfmc

#endif
