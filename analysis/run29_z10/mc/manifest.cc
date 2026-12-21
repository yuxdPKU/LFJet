#include "manifest.h"
#include "raw_input.h"
#include "../include/lfjet_hash.h"

#include <boost/json/src.hpp>

#include <algorithm>
#include <array>
#include <cerrno>
#include <cstdint>
#include <cstdlib>
#include <filesystem>
#include <iostream>
#include <optional>
#include <set>
#include <sstream>
#include <stdexcept>
#include <string_view>
#include <system_error>
#include <utility>
#include <vector>

#include <fcntl.h>
#include <pwd.h>
#include <sys/stat.h>
#include <unistd.h>

namespace lfmc
{
namespace
{
namespace fs = std::filesystem;
namespace json = boost::json;
constexpr int run = 29;
constexpr int events = 1000;
constexpr char output_root[] = "/sphenix/u/xyu3/hftg01/LFJet/pp_sim_run29";

struct Sample
{
  const char* name;
  const char* generator;
  int segments;
};

constexpr std::array<Sample, 4> samples{{
    {"MB", "pythia8_Detroit", 10000},
    {"Jet10GeV", "pythia8_Jet10", 10000},
    {"Jet12GeV", "pythia8_Jet12", 10000},
    {"Jet20GeV", "pythia8_Jet20", 10000},
}};

constexpr std::array<std::pair<const char*, const char*>, 6> streams{{
    {"g4", "G4Hits"},
    {"calo", "DST_CALO_CLUSTER"},
    {"truth", "DST_TRUTH_JET"},
    {"mbd", "DST_MBD_EPD"},
    {"trkr", "DST_TRKR_HIT"},
    {"hittruth", "DST_TRUTH"},
}};

constexpr std::array<const char*, 3> required_channels{{"mctruth", "mc_track_match", "jet_reco"}};
constexpr std::array<const char*, 4> optional_channels{{
    "pipi_reco", "ppi_reco", "pipi_likesign_reco", "ppi_likesign_reco",
}};

struct Options
{
  fs::path root = output_root;
  std::optional<fs::path> pilot;
  fs::path out;
  bool partial = false;
  bool check_sizes = false;
  bool help = false;
  std::set<std::string> selected;
};

struct Row
{
  std::string sample;
  int segment, events;
  fs::path directory;
  std::string version;
};

class FileDescriptor
{
 public:
  explicit FileDescriptor(int descriptor)
    : m_fd(descriptor)
  {
  }
  FileDescriptor(const FileDescriptor&) = delete;
  FileDescriptor& operator=(const FileDescriptor&) = delete;
  ~FileDescriptor()
  {
    if (m_fd >= 0)
    {
      ::close(m_fd);
    }
  }
  int get() const { return m_fd; }
  void close()
  {
    if (::close(std::exchange(m_fd, -1)) != 0)
    {
      throw std::system_error(errno, std::generic_category(), "closing manifest");
    }
  }

 private:
  int m_fd;
};

void usage(std::ostream& out)
{
  out << "Usage: manifest [--root DIR | --pilot DIR] --out FILE [--partial]\n"
      << "                [--check-sizes] [--sample {MB,Jet10GeV,Jet12GeV,Jet20GeV} ...]\n"
      << "List validated Run 29 MC segments for offline LFJet corrections.\n";
}

Options parse_options(int argc, char** argv)
{
  Options opt;
  bool explicit_root = false;
  for (int i = 1; i < argc; ++i)
  {
    const std::string arg = argv[i];
    const std::size_t equal = arg.find('=');
    const std::string flag = arg.substr(0, equal);
    const auto next_value = [&]() -> std::string
    {
      if (equal != std::string::npos)
      {
        return arg.substr(equal + 1);
      }
      if (i + 1 >= argc || argv[i+1][0] == '-')
      {
        throw std::invalid_argument(flag + " needs a value");
      }
      return argv[++i];
    };
    if (arg == "--help" || arg == "-h")
    {
      opt.help = true;
      return opt;
    }
    if (arg == "--partial") opt.partial = true;
    else if (arg == "--check-sizes") opt.check_sizes = true;
    else if (flag == "--root")
    {
      explicit_root = true;
      opt.root = next_value();
    }
    else if (flag == "--pilot") opt.pilot = next_value();
    else if (flag == "--out") opt.out = next_value();
    else if (flag == "--sample")
    {
      const auto select = [&](const std::string& name)
      {
        if (std::none_of(samples.begin(), samples.end(),
                         [&name](const auto& sample) { return name == sample.name; }))
        {
          throw std::invalid_argument("Unknown sample: " + name);
        }
        opt.selected.insert(name);
      };
      select(next_value());
      while (i + 1 < argc && argv[i+1][0] != '-')
      {
        select(argv[++i]);
      }
    }
    else
    {
      throw std::invalid_argument("Unknown flag: " + arg);
    }
  }
  if (opt.out.empty()) throw std::invalid_argument("--out is required");
  if (explicit_root && opt.pilot) throw std::invalid_argument("--root and --pilot are mutually exclusive");
  return opt;
}

fs::path expand_absolute(const fs::path& path)
{
  const std::string input = path.string();
  if (input.empty())
  {
    throw std::invalid_argument("Missing path");
  }
  if (input.front() != '~')
  {
    return fs::absolute(path);
  }

  const auto separator = input.find('/');
  const std::string head = input.substr(0, separator);
  const char* home = nullptr;
  if (head == "~")
  {
    home = std::getenv("HOME");
    if (!home)
    {
      if (const auto* person = ::getpwuid(::getuid())) home = person->pw_dir;
    }
  }
  else if (const auto* person = ::getpwnam(head.c_str() + 1))
  {
    home = person->pw_dir;
  }
  return home ? fs::absolute(std::string(home) + (separator == std::string::npos ? "" : input.substr(separator)))
              : fs::absolute(path);
}

fs::path absolute_directory(const fs::path& path)
{
  const auto result = expand_absolute(path);
  if (result.string().find_first_of("\t\r\n") != std::string::npos)
  {
    throw std::invalid_argument("Directory cannot be represented in TSV: " + result.string());
  }
  if (!fs::is_directory(result))
  {
    throw std::runtime_error("Missing directory: " + result.string());
  }
  return result;
}

using raw::padded;
using raw::product_name;

std::uintmax_t product_size(const fs::path& path)
{
  struct stat info{};
  if (::lstat(path.c_str(), &info) != 0)
  {
    throw std::system_error(errno, std::generic_category(), path.string());
  }
  if (!S_ISREG(info.st_mode) || info.st_size <= 0)
  {
    throw std::runtime_error("Empty or nonregular output: " + path.string());
  }
  return static_cast<std::uintmax_t>(info.st_size);
}

std::optional<json::value> read_marker(const fs::path& path)
{
  const int descriptor = ::open(path.c_str(), O_RDONLY | O_NOFOLLOW | O_NONBLOCK);
  if (descriptor < 0)
  {
    if (errno == ENOENT)
    {
      return std::nullopt;
    }
    throw std::system_error(errno, std::generic_category(), path.string());
  }
  const FileDescriptor input(descriptor);
  struct stat info{};
  if (::fstat(input.get(), &info) != 0)
  {
    throw std::system_error(errno, std::generic_category(), path.string());
  }
  if (!S_ISREG(info.st_mode))
  {
    throw std::runtime_error("Completion marker is not a regular file");
  }

  std::string contents;
  char buffer[4096];
  while (true)
  {
    const auto count = ::read(input.get(), buffer, sizeof(buffer));
    if (count == 0)
    {
      break;
    }
    if (count < 0)
    {
      if (errno == EINTR) continue;
      throw std::system_error(errno, std::generic_category(), path.string());
    }
    contents.append(buffer, static_cast<std::size_t>(count));
  }
  return json::parse(json::string_view(contents.data(), contents.size()));
}

const json::value& field(const json::object& obj, const char* name)
{
  const auto found = obj.find(name);
  if (found == obj.end())
  {
    throw std::runtime_error(std::string("Missing field: ") + name);
  }
  return found->value();
}

std::string text_field(const json::value& value, const char* name)
{
  if (!value.is_string())
  {
    throw std::runtime_error(std::string("Expected a string for ") + name);
  }
  const auto& text = value.as_string();
  return std::string(text.data(), text.size());
}

void expect(const json::object& obj, const char* name, int expected)
{
  const auto& item = field(obj, name);
  if (!item.is_int64() || item.as_int64() != expected)
  {
    throw std::runtime_error(std::string("Unexpected ") + name);
  }
}

void expect(const json::object& obj, const char* name, const char* expected)
{
  if (text_field(field(obj, name), name) != expected)
  {
    throw std::runtime_error(std::string("Unexpected ") + name);
  }
}

bool validate_marker(const raw::Location& source, const Sample& sample, int segment, bool check_sizes)
{
  const auto& directory = source.directory;
  const auto document = source.indexed
      ? std::optional<json::value>{json::parse(raw::index_for(source.marker).line(segment))}
      : read_marker(source.marker);
  if (!document)
  {
    return false;
  }
  if (!document->is_object())
  {
    throw std::runtime_error("Completion marker is not an object");
  }

  const auto& marker = document->as_object();
  expect(marker, "schema_version", 2);
  expect(marker, "run", run);
  expect(marker, "sample", sample.name);
  expect(marker, "physical_sample", sample.generator);
  expect(marker, "segment", segment);
  expect(marker, "events", events);
  expect(marker, "code_digest", expected_code);
  const auto& checksums = field(marker, "code_sha256").as_object();
  if (checksums.empty())
  {
    throw std::runtime_error("Missing source checksum inventory");
  }
  // The worker hashes the compact JSON object sorted by source filename.
  std::map<std::string, std::string> sorted_checksums;
  for (const auto& item : checksums)
  {
    sorted_checksums.emplace(std::string(item.key().data(), item.key().size()),
                             text_field(item.value(), "source checksum"));
  }
  json::object canonical;
  for (const auto& [name, checksum] : sorted_checksums)
  {
    canonical.emplace(json::string_view(name.data(), name.size()), json::value(checksum));
  }
  if (sha256(json::serialize(canonical)) != expected_code)
  {
    throw std::runtime_error("Source checksum inventory does not match the production digest");
  }

  const auto& inputs = field(marker, "inputs").as_object();
  if (inputs.size() != streams.size())
  {
    throw std::runtime_error("Missing or unexpected input streams");
  }
  for (const auto& [name, prefix] : streams)
  {
    const fs::path source = text_field(field(inputs, name), name);
    const std::string basename = std::string(prefix) + "_" + sample.generator + "-" +
                                 padded(run,10) + "-" + padded(segment,6) + ".root";
    if (!source.is_absolute() || source.filename() != basename)
    {
      throw std::runtime_error(std::string("Unexpected ") + name + " input path");
    }
  }
  expect(field(marker, "output_entries").as_object(), "truth_jet", events);

  const auto& files = field(marker, "files").as_object();
  std::set<std::string> allowed;
  for (const char* channel : required_channels)
  {
    const std::string name = product_name(channel, segment);
    field(files, name.c_str());
    allowed.insert(name);
  }
  for (const char* channel : optional_channels)
  {
    allowed.insert(product_name(channel, segment));
  }
  for (const char* channel : {"pipi_reco", "ppi_reco"})
  {
    const std::string name = product_name(channel, segment);
    const bool listed = files.find(json::string_view(name.data(), name.size())) != files.end();
    if (fs::is_regular_file(directory / name) != listed)
    {
      throw std::runtime_error("OS product list differs from disk for " + name);
    }
  }
  for (const auto& item : files)
  {
    const std::string name(item.key().data(), item.key().size());
    if (!allowed.count(name))
    {
      throw std::runtime_error("Unexpected ROOT output in inventory: " + name);
    }
    const auto& value = item.value();
    std::uintmax_t size = 0;
    if (value.is_int64() && value.as_int64() > 0)
    {
      size = static_cast<std::uintmax_t>(value.as_int64());
    }
    else if (value.is_uint64())
    {
      size = value.as_uint64();
    }
    if (size == 0)
    {
      throw std::runtime_error("Invalid recorded size for " + name);
    }
    if (check_sizes && product_size(directory / name) != size)
    {
      throw std::runtime_error("Output size differs from marker for " + name);
    }
  }
  return true;
}

void scan_sample(const fs::path& root, const Sample& sample, bool check_sizes,
                 std::vector<Row>& rows, int& missing, int& invalid)
{
  std::set<int> candidates;
  const auto sample_dir = root / sample.name;
  if (fs::is_symlink(fs::symlink_status(sample_dir)))
  {
    throw std::runtime_error("Sample directory is a symlink: " + sample_dir.string());
  }
  if (fs::exists(sample_dir))
  {
    for (const auto& entry : fs::directory_iterator(sample_dir))
    {
      const std::string name = entry.path().filename().string();
      if (name.size() == 6 && name.find_first_not_of("0123456789") == std::string::npos &&
          fs::is_directory(entry.symlink_status()))
      {
        const int segment = std::stoi(name);
        if (segment < sample.segments) candidates.insert(segment);
      }
    }
  }

  const auto manifests = sample_dir / "manifests";
  const auto status = fs::symlink_status(manifests);
  if (fs::exists(status))
  {
    if (!fs::is_directory(status)) throw std::runtime_error("Invalid marker directory " + manifests.string());
    for (const auto& entry : fs::directory_iterator(manifests))
    {
      const auto name = entry.path().stem().string();
      if (entry.path().extension() != ".json" || name.size() != 6 ||
          name.find_first_not_of("0123456789") != std::string::npos) continue;
      const int id = std::stoi(name);
      if (id < sample.segments) candidates.insert(id);
    }
  }

  if (candidates.size() < static_cast<std::size_t>(sample.segments))
  {
    const auto path = raw::index_path(sample_dir);
    if (!path.empty())
    {
      const auto size = raw::index_for(path).size();
      if (size > static_cast<std::size_t>(sample.segments))
        throw std::runtime_error("Segment index exceeds the Run 29 production plan: " + path.string());
      for (std::size_t id = 0; id < size; ++id) candidates.insert(static_cast<int>(id));
    }
  }
  int missing_markers = 0, bad = 0, passed = 0;
  std::vector<std::pair<int, std::string>> examples;
  for (int segment : candidates)
  {
    try
    {
      const auto source = raw::locate(sample_dir,segment);
      if (!validate_marker(source, sample, segment, check_sizes))
      {
        ++missing_markers;
        continue;
      }
      rows.push_back({sample.name, segment, events, source.directory, expected_code});
      ++passed;
    }
    catch (const std::exception& error)
    {
      ++bad;
      if (examples.size() < 5) examples.emplace_back(segment, error.what());
    }
  }

  const int absent = sample.segments - static_cast<int>(candidates.size());
  std::cerr << sample.name << ": " << passed << "/" << sample.segments << " validated, " << absent
            << " segments absent, " << missing_markers << " without markers, " << bad << " invalid\n";
  for (const auto& [segment, error] : examples)
  {
    std::cerr << "  " << sample.name << "/" << padded(segment,6) << ": " << error << '\n';
  }
  missing += absent + missing_markers;
  invalid += bad;
}

std::vector<Row> collect_rows(const Options& opt)
{
  if (opt.pilot)
  {
    if (!opt.selected.empty() && opt.selected != std::set<std::string>{"MB"})
    {
      throw std::invalid_argument("The pilot contains MB segment 0 only");
    }
    const auto directory = absolute_directory(*opt.pilot);
    for (const char* channel : required_channels)
    {
      product_size(directory / product_name(channel, 0));
    }
    std::cerr << "Pilot: MB segment 000000 only, 100 events\n";
    return {{"MB", 0, 100, directory, "pilot"}};
  }

  const auto root = absolute_directory(opt.root);
  int missing = 0, invalid = 0;
  std::vector<Row> rows;
  for (const auto& sample : samples)
  {
    if (opt.selected.empty() || opt.selected.count(sample.name))
    {
      scan_sample(root, sample, opt.check_sizes, rows, missing, invalid);
    }
  }
  if (invalid)
  {
    throw std::runtime_error(std::to_string(invalid) + " invalid production markers or products");
  }
  if (missing && !opt.partial)
  {
    throw std::runtime_error(std::to_string(missing) +
                             " segments are not yet committed; use --partial for a preliminary manifest");
  }
  return rows;
}

void write_manifest(const fs::path& output, const std::vector<Row>& rows)
{
  const auto destination = expand_absolute(output);
  const auto status = fs::symlink_status(destination);
  if (fs::is_symlink(status) || (fs::exists(status) && !fs::is_regular_file(status)))
  {
    throw std::runtime_error("Output is not a regular manifest file: " + destination.string());
  }
  fs::create_directories(destination.parent_path());
  std::string template_name = (destination.parent_path() / ("." + destination.filename().string() + "-XXXXXX")).string();
  FileDescriptor descriptor(::mkstemp(template_name.data()));
  if (descriptor.get() < 0)
  {
    throw std::system_error(errno, std::generic_category(), template_name);
  }

  try
  {
    std::ostringstream contents;
    for (const auto& row : rows)
    {
      contents << row.sample << '\t' << row.segment << '\t' << row.events << '\t' << row.directory.string()
               << '\t' << row.version << '\n';
    }
    const std::string text = contents.str();
    std::size_t written = 0;
    while (written < text.size())
    {
      const auto count = ::write(descriptor.get(), text.data() + written, text.size() - written);
      if (count < 0 && errno == EINTR) continue;
      if (count <= 0)
      {
        throw std::system_error(count < 0 ? errno : EIO, std::generic_category(), template_name);
      }
      written += static_cast<std::size_t>(count);
    }
    if (::fsync(descriptor.get()) != 0)
    {
      throw std::system_error(errno, std::generic_category(), template_name);
    }
    descriptor.close();
    fs::rename(template_name, destination);
  }
  catch (...)
  {
    std::error_code ignored;
    fs::remove(template_name, ignored);
    throw;
  }
}
}  // namespace

std::map<std::string, int> planned_segments()
{
  std::map<std::string, int> result;
  for (const auto& sample : samples)
  {
    result.emplace(sample.name, sample.segments);
  }
  return result;
}

void verify_source_segment(const std::string& dir,const std::string& name,int id)
{
  for (const auto &sample:samples)
    if (name==sample.name && id>=0 && id<sample.segments &&
        validate_marker(raw::from_path(dir,id),sample,id,true)) return;
  throw std::runtime_error("Incomplete or invalid segment "+dir);
}

int manifest_main(int argc, char** argv)
{
  Options opt;
  try
  {
    opt = parse_options(argc, argv);
  }
  catch (const std::invalid_argument& error)
  {
    usage(std::cerr);
    std::cerr << "manifest: " << error.what() << '\n';
    return 2;
  }
  if (opt.help)
  {
    usage(std::cout);
    return 0;
  }
  try
  {
    const auto rows = collect_rows(opt);
    write_manifest(opt.out, rows);
    long long total_events = 0;
    for (const auto& row : rows) total_events += row.events;
    std::cerr << "Wrote " << rows.size() << " segments and " << total_events << " events to "
              << opt.out.string() << '\n';
    return 0;
  }
  catch (const std::exception& error)
  {
    std::cerr << "MC manifest failed: " << error.what() << '\n';
    return 1;
  }
}
}  // namespace lfmc
