#ifndef LFJET_MERGE_TREES_H
#define LFJET_MERGE_TREES_H

#include <TBranch.h>
#include <TCollection.h>
#include <TDirectory.h>
#include <TFile.h>
#include <TLeaf.h>
#include <TNamed.h>
#include <TObjArray.h>
#include <TTree.h>

#include <algorithm>
#include <limits>
#include <map>
#include <memory>
#include <stdexcept>
#include <string>
#include <utility>
#include <vector>

namespace lfmerge
{
class Writer
{
 public:
  Writer(const std::string& outpath, const std::string& sample,
         const std::string& channel, const std::string& digest)
    : m_path(outpath), m_sample(sample), m_digest(digest),
      m_addSegment(channel != "mctruth" && channel != "mc_track_match"),
      m_optional(channel == "pipi_reco" || channel == "ppi_reco" ||
                 channel == "pipi_likesign_reco" || channel == "ppi_likesign_reco")
  {
    if (channel == "mctruth")
    {
      for (const char* name : {"truth_jet", "truth_v0", "hepmc_v0", "decay_finder"}) m_trees.try_emplace(name);
    }
    else if (channel == "mc_track_match") m_trees.try_emplace("TrackTruthMatches");
    else if (channel=="vertex_qa") m_trees.try_emplace("VertexQA");
    else if (channel == "jet_reco") m_trees.try_emplace("jettree");
    else if (m_optional) m_trees.try_emplace("DecayTree");
    else throw std::invalid_argument("Unexpected ROOT channel " + channel);

    // ROOT's default tree-size limit may silently split a large merged file.
    TTree::SetMaxTreeSize(std::numeric_limits<Long64_t>::max());
    TDirectory::TContext context;
    m_file.reset(TFile::Open(m_path.c_str(), "CREATE"));
    if (!m_file || m_file->IsZombie() || !m_file->IsWritable())
    {
      throw std::runtime_error("Cannot create new ROOT output " + m_path);
    }
  }

  void append(int segment, int events, const std::string& source,
              const std::map<std::string, long long>& entries)
  {
    require_open();
    if (segment < 0 || events <= 0 ||
        (!m_segments.empty() && segment <= m_segments.back().number))
    {
      throw std::runtime_error("Invalid or out-of-order segment " + std::to_string(segment));
    }
    Segment row{segment, events, {}};
    if (entries.size() != m_trees.size())
    {
      throw std::runtime_error("Wrong number of declared trees for segment " + std::to_string(segment));
    }
    for (const auto& [name, state] : m_trees)
    {
      const auto found = entries.find(name);
      const Long64_t first = state.tree ? state.tree->GetEntries() : 0;
      if (found == entries.end() || found->second < 0 ||
          found->second > std::numeric_limits<Long64_t>::max() - first)
      {
        throw std::runtime_error("Invalid declared entry count for tree " + name);
      }
      row.ranges.emplace(name, Range{first, found->second});
    }

    if (source.empty())
    {
      if (!m_optional || row.ranges.at("DecayTree").count != 0)
      {
        throw std::runtime_error("Missing ROOT input for segment " + std::to_string(segment));
      }
      m_segments.push_back(std::move(row));
      return;
    }

    // Restore the caller's ROOT directory only after the input file is closed.
    TDirectory::TContext restore;
    auto input = open_read(source);
    std::map<std::string, TTree*> trees;
    std::map<std::string, std::vector<std::string>> schemas;
    for (const auto& [name, state] : m_trees)
    {
      TTree& tree = get_tree(*input, name);
      verify_size(tree, row.ranges.at(name).count);
      schemas[name] = schema(tree);
      if (schemas.at(name).empty())
      {
        throw std::runtime_error("Input tree has no branches: " + source + "/" + name);
      }
      if (state.tree && state.schema != schemas.at(name))
      {
        throw std::runtime_error("Branch schema mismatch in " + source + "/" + name);
      }
      if (tree.GetBranch("segment"))
      {
        const SegmentLeaf seg = segment_leaf(tree);
        for (Long64_t i = 0; i < tree.GetEntries(); ++i)
        {
          check_segment(seg, i, segment, source + "/" + name);
        }
      }
      else if (!m_addSegment)
      {
        throw std::runtime_error("Truth input has no segment branch: " + source + "/" + name);
      }
      trees.emplace(name, &tree);
    }
    TIter next(input->GetListOfKeys());
    while (const auto* key = next())
    {
      if (!trees.count(key->GetName()))
      {
        throw std::runtime_error("Unexpected ROOT key " + std::string(key->GetName()) + " in " + source);
      }
    }

    {
      TDirectory::TContext output(m_file.get());
      for (const auto& [name, from] : trees)
      {
        auto& state = m_trees.at(name);
        if (!state.tree)
        {
          state.tree = from->CloneTree(0);
          if (!state.tree)
          {
            throw std::runtime_error("Cannot clone tree structure from " + source + "/" + name);
          }
          state.tree->SetDirectory(m_file.get());
          state.schema = std::move(schemas.at(name));
          if (schema(*state.tree) != state.schema)
          {
            throw std::runtime_error("Cloned tree schema differs from input: " + source + "/" + name);
          }
          state.needsSegment = !from->GetBranch("segment");
        }

        const Range range = row.ranges.at(name);
        if (range.count != 0 && state.tree->CopyEntries(from, -1, "fast") < 0)
        {
          throw std::runtime_error("Fast copying failed for " + source + "/" + name);
        }
        // CloneTree can share addresses with the first source. Never retain
        // an address belonging to the input file after it leaves this scope.
        from->CopyAddresses(state.tree, true);
        verify_size(*state.tree, range.first + range.count);
        if (state.tree->GetCurrentFile() != m_file.get())
        {
          throw std::runtime_error("ROOT unexpectedly opened a split output");
        }
      }
    }
    m_segments.push_back(std::move(row));
  }

  void finish()
  {
    require_open();
    if (m_segments.empty())
    {
      throw std::runtime_error("Cannot merge an empty batch");
    }
    for (const auto& [name, state] : m_trees)
    {
      if (!state.tree && !m_optional)
      {
        throw std::runtime_error("No input ROOT tree available for " + name + " in this batch");
      }
    }

    {
      TDirectory::TContext output(m_file.get());
      for (auto& [name, state] : m_trees)
      {
        if (!state.tree)
        {
          continue;  // An entirely absent optional channel has only index and provenance.
        }
        if (state.needsSegment)
        {
          stamp_segments(*state.tree, name);
        }
        const Range& last = m_segments.back().ranges.at(name);
        verify_size(*state.tree, last.first + last.count);
        state.schema = schema(*state.tree);
      }

      auto* index = new TTree("LFJetSegments", "Original segment event exposure and merged tree entry ranges");
      index->SetDirectory(m_file.get());
      write_index(*index);
      if (TNamed("LFJetSample", m_sample.c_str()).Write("LFJetSample", TObject::kOverwrite) <= 0 ||
          TNamed("LFJetCode", m_digest.c_str()).Write("LFJetCode", TObject::kOverwrite) <= 0 ||
          m_file->Write("", TObject::kOverwrite) <= 0 || m_file->TestBit(TFile::kWriteError))
      {
        throw std::runtime_error("Failed to write merged output " + m_path);
      }
    }
    m_file->Close();
    if (m_file->TestBit(TFile::kWriteError))
    {
      throw std::runtime_error("ROOT reported an error closing " + m_path);
    }
    m_file.reset();
    check_output();
  }

 private:
  struct Range
  {
    Long64_t first = 0;
    Long64_t count = 0;
  };

  struct Segment
  {
    int number;
    int events;
    std::map<std::string, Range> ranges;
  };

  struct OutputTree
  {
    TTree* tree = nullptr;
    bool needsSegment = false;
    std::vector<std::string> schema;
  };

  struct SegmentLeaf
  {
    TBranch* branch;
    TLeaf* leaf;
  };

  void require_open() const
  {
    if (!m_file || !m_file->IsOpen())
    {
      throw std::runtime_error("Output already closed: " + m_path);
    }
  }

  static std::unique_ptr<TFile> open_read(const std::string& path)
  {
    std::unique_ptr<TFile> file(TFile::Open(path.c_str(), "READ"));
    if (!file || file->IsZombie() || file->TestBit(TFile::kRecovered))
    {
      throw std::runtime_error("Cannot read intact ROOT file " + path);
    }
    return file;
  }

  static TTree& get_tree(TFile& file, const std::string& name)
  {
    TTree* tree = nullptr;
    file.GetObject(name.c_str(), tree);
    if (!tree)
    {
      throw std::runtime_error("Missing TTree " + name + " in " + file.GetName());
    }
    return *tree;
  }

  static void verify_size(TTree& tree, Long64_t expected)
  {
    if (tree.GetEntries() != expected)
    {
      throw std::runtime_error("Unexpected entry count in " + std::string(tree.GetName()));
    }
    TIter next(tree.GetListOfBranches());
    while (auto* item = next())
    {
      auto* branch = static_cast<TBranch*>(item);
      if (branch->GetEntries() != expected)
      {
        throw std::runtime_error("Entry count mismatch in " + std::string(tree.GetName()) + "/" + branch->GetName());
      }
    }
  }

  static void describe_branches(const TObjArray* branches, std::vector<std::string>& result)
  {
    TIter next(branches);
    while (auto* item = next())
    {
      auto* branch = static_cast<TBranch*>(item);
      result.push_back(std::string("B:") + branch->GetName() + ":" + branch->GetClassName() + ":" +
                       branch->GetTitle() + ":" + std::to_string(branch->GetSplitLevel()));
      TIter leaves(branch->GetListOfLeaves());
      while (auto* object = leaves())
      {
        const auto* leaf = static_cast<TLeaf*>(object);
        const auto* count = leaf->GetLeafCount();
        result.push_back(std::string("L:") + leaf->GetName() + ":" + leaf->GetTypeName() + ":" +
                         leaf->GetTitle() + ":" + std::to_string(leaf->GetLenStatic()) + ":" +
                         (count ? count->GetName() : ""));
      }
      describe_branches(branch->GetListOfBranches(), result);
      result.emplace_back("/");
    }
  }

  static std::vector<std::string> schema(TTree& tree)
  {
    std::vector<std::string> result;
    describe_branches(tree.GetListOfBranches(), result);
    return result;
  }

  static SegmentLeaf segment_leaf(TTree& tree)
  {
    const auto segment = SegmentLeaf{tree.GetBranch("segment"), tree.GetLeaf("segment")};
    if (!segment.branch || !segment.leaf || segment.leaf->GetBranch() != segment.branch ||
        std::string(segment.leaf->GetTypeName()) != "Int_t" ||
        segment.leaf->GetLenStatic() != 1 || segment.leaf->GetLeafCount())
    {
      throw std::runtime_error("Expected an Int_t segment branch in " + std::string(tree.GetName()));
    }
    return segment;
  }

  static void check_segment(const SegmentLeaf& segment, Long64_t entry, int expected,
                            const std::string& description)
  {
    if (segment.branch->GetEntry(entry) <= 0 || segment.leaf->GetValue() != expected)
    {
      throw std::runtime_error("Wrong segment at entry " + std::to_string(entry) + " in " + description);
    }
  }

  void stamp_segments(TTree& tree, const std::string& name) const
  {
    Int_t value = 0;
    auto* branch = tree.Branch("segment", &value, "segment/I");
    if (!branch)
    {
      throw std::runtime_error("Cannot create segment branch in " + name);
    }
    for (const auto& row : m_segments)
    {
      value = row.number;
      const auto& range = row.ranges.at(name);
      for (Long64_t i = 0; i < range.count; ++i)
      {
        if (branch->Fill() < 0)
        {
          throw std::runtime_error("Cannot stamp segment branch in " + name);
        }
      }
    }
    branch->ResetAddress();
  }

  void write_index(TTree& tree) const
  {
    Int_t segment = 0, events = 0;
    tree.Branch("segment", &segment, "segment/I");
    tree.Branch("events", &events, "events/I");
    std::map<std::string, Range> fields;
    for (const auto& [name, state] : m_trees)
    {
      auto& field = fields[name];
      const std::string first = "first_" + name;
      const std::string count = "count_" + name;
      tree.Branch(first.c_str(), &field.first, (first + "/L").c_str());
      tree.Branch(count.c_str(), &field.count, (count + "/L").c_str());
    }
    for (const auto& row : m_segments)
    {
      segment = row.number;
      events = row.events;
      for (auto& [name, field] : fields)
      {
        field = row.ranges.at(name);
      }
      if (tree.Fill() < 0)
      {
        throw std::runtime_error("Cannot write LFJetSegments row");
      }
    }
    tree.ResetBranchAddresses();
    verify_size(tree, m_segments.size());
  }

  void check_output() const
  {
    TDirectory::TContext restore;
    auto output = open_read(m_path);
    const auto* sample = output->Get<TNamed>("LFJetSample");
    const auto* code = output->Get<TNamed>("LFJetCode");
    if (!sample || !code || m_sample != sample->GetTitle() || m_digest != code->GetTitle())
    {
      throw std::runtime_error("Reopened merge has missing or wrong provenance");
    }

    auto& index = get_tree(*output, "LFJetSegments");
    verify_size(index, m_segments.size());
    const SegmentLeaf index_segment = segment_leaf(index);
    auto* exposure = index.GetLeaf("events");
    if (!exposure)
    {
      throw std::runtime_error("Reopened LFJetSegments has no events field");
    }
    for (const auto& [name, state] : m_trees)
    {
      const Range& last = m_segments.back().ranges.at(name);
      SegmentLeaf segment{nullptr, nullptr};
      if (!state.schema.empty())
      {
        auto& tree = get_tree(*output, name);
        verify_size(tree, last.first + last.count);
        if (schema(tree) != state.schema)
        {
          throw std::runtime_error("Reopened output has wrong branch schema for " + name);
        }
        segment = segment_leaf(tree);
      }
      auto* first = index.GetLeaf(("first_" + name).c_str());
      auto* count = index.GetLeaf(("count_" + name).c_str());
      if (!first || !count)
      {
        throw std::runtime_error("Reopened LFJetSegments lacks entry ranges for " + name);
      }
      for (std::size_t i = 0; i < m_segments.size(); ++i)
      {
        const auto& row = m_segments[i];
        const Range& range = row.ranges.at(name);
        if (index.GetEntry(i) <= 0 || index_segment.leaf->GetValueLong64() != row.number ||
            exposure->GetValueLong64() != row.events || first->GetValueLong64() != range.first ||
            count->GetValueLong64() != range.count)
        {
          throw std::runtime_error("Reopened LFJetSegments row disagrees with input ranges");
        }
        if (range.count != 0)
        {
          check_segment(segment, range.first, row.number, name);
          check_segment(segment, range.first + range.count - 1, row.number, name);
        }
      }
    }
  }

  std::string m_path, m_sample, m_digest;
  bool m_addSegment, m_optional;
  std::map<std::string, OutputTree> m_trees;
  std::vector<Segment> m_segments;
  std::unique_ptr<TFile> m_file;
};
}  // namespace lfmerge

#endif
