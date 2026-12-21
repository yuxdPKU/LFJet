#pragma once

#include <filesystem>
#include <fstream>
#include <vector>
#include <stdexcept>
#include <string>

namespace lfmc::raw
{
namespace fs = std::filesystem;

inline std::string padded(int number, std::size_t width)
{
  if (number < 0) throw std::invalid_argument("Negative Run 29 index");
  auto value = std::to_string(number);
  if (value.size() < width) value.insert(0, width - value.size(), '0');
  return value;
}

inline std::string product_name(const std::string& channel, int segment)
{
  return channel + "/outputKFParticle_" + channel + "_00000029_" + padded(segment,5) + "_00000.root";
}

struct Location
{
  fs::path directory, marker;
  bool flat;
  bool indexed = false;
};

// Frozen merge/segments.jsonl contains one schema-2 object per segment, in
// order from zero. Index line offsets once and keep the file open for scans.
// A later line must never silently stand in for a missing segment: the caller
// checks the embedded sample, segment, run, digest and product inventory.
class SegmentIndex
{
 public:
  explicit SegmentIndex(const fs::path& path) : path_(path), in_(path,std::ios::binary)
  {
    if (!in_) throw std::runtime_error("Cannot open segment index " + path.string());
    std::string line;
    std::streamoff start = 0;
    while (std::getline(in_,line))
    {
      offsets_.push_back(start);
      start += static_cast<std::streamoff>(line.size()) + 1;
    }
    if (in_.bad()) throw std::runtime_error("Cannot read segment index " + path.string());
    in_.clear();
  }

  const fs::path& path() const { return path_; }
  std::size_t size() const { return offsets_.size(); }
  std::string line(int id)
  {
    in_.clear();
    in_.seekg(offsets_.at(id));
    std::string value;
    if (!std::getline(in_,value)) throw std::runtime_error("Unreadable segment entry in " + path_.string());
    return value;
  }

 private:
  fs::path path_;
  std::ifstream in_;
  std::vector<std::streamoff> offsets_;
};

inline SegmentIndex& index_for(const fs::path& path)
{
  static thread_local SegmentIndex index(path);
  if (index.path() != path) index = SegmentIndex(path);
  return index;
}

inline fs::path index_path(const fs::path& sample)
{
  const auto path = sample / "merge" / "segments.jsonl";
  const auto info = fs::symlink_status(path);
  if (!fs::exists(info)) return {};
  if (!fs::is_regular_file(info) || fs::is_symlink(fs::symlink_status(path.parent_path())))
    throw std::runtime_error("Invalid segment index " + path.string());
  return path;
}

// Production TSVs can point at the sample or the former six-digit directory.
// Prefer a single current marker. Only fall back to the frozen index if
// both legacy and flat marker files are absent.
inline Location locate(const fs::path& sample, int segment)
{
  const auto leaf = padded(segment,6);
  const auto nested = sample / leaf;
  const auto legacy = nested / "_SUCCESS.json";
  const auto marker = sample / "manifests" / (leaf + ".json");
  const auto status = fs::symlink_status(marker);
  if (fs::exists(status))
  {
    if (!fs::is_regular_file(status) || fs::is_symlink(fs::symlink_status(marker.parent_path())))
      throw std::runtime_error("Invalid flat marker: " + marker.string());
    if (fs::exists(fs::symlink_status(legacy)))
      throw std::runtime_error("Duplicate completion markers for " + nested.string());
    return {sample,marker,true};
  }
  if (!fs::exists(fs::symlink_status(legacy)))
  {
    const auto path = index_path(sample);
    if (!path.empty() && static_cast<std::size_t>(segment) < index_for(path).size())
      return {sample,path,true,true};
  }
  return {nested,legacy,false};
}

inline Location from_path(const fs::path& input, int segment)
{
  const auto path = input.filename().empty() ? input.parent_path() : input;
  if (path.filename() == padded(segment,6)) return locate(path.parent_path(),segment);
  if (fs::exists(path / "manifests") || !index_path(path).empty()) return locate(path,segment);
  // Standalone 100-event pilot directories have no production marker.
  return {path,path / "_SUCCESS.json",false};
}
} // namespace lfmc::raw
