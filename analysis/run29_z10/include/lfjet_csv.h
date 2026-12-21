#pragma once
#include <cmath>
#include <filesystem>
#include <fstream>
#include <iomanip>
#include <limits>
#include <map>
#include <sstream>
#include <stdexcept>
#include <string>
#include <vector>
#include <unistd.h>

namespace lfmc
{
using Row = std::map<std::string, std::string>;
using Fields = std::vector<std::string>;

inline std::string number(double x)
{
  std::ostringstream s;
  s << std::setprecision(std::numeric_limits<double>::max_digits10) << x;
  return s.str();
}
inline double as_double(const std::string &s)
{
  std::size_t end;
  const double x = std::stod(s, &end);
  if (end != s.size()) throw std::invalid_argument("Not a number: " + s);
  return x;
}
inline int as_int(const std::string &s)
{
  std::size_t end;
  const int x = std::stoi(s, &end);
  if (end != s.size()) throw std::invalid_argument("Not an integer: " + s);
  return x;
}

inline Fields split_fields(const std::string &text, char delimiter)
{
  Fields result;
  std::istringstream s(text);
  std::string value;
  while (std::getline(s, value, delimiter)) result.push_back(value);
  if (!text.empty() && text.back() == delimiter) result.emplace_back();
  return result;
}

// Accept quoted titles, run lists and multiline ROOT metadata as well as numeric tables.
inline bool read_record(std::istream &in, Fields &fields)
{
  fields.clear();
  if (in.peek() == EOF) return false;
  std::string value;
  bool quoted = false, closed = false;
  char ch;
  while (in.get(ch))
  {
    if (quoted)
    {
      if (ch != '"') value += ch;
      else if (in.peek() == '"') { in.get(); value += '"'; }
      else { quoted = false; closed = true; }
    }
    else if (ch == ',' || ch == '\n' || ch == '\r')
    {
      fields.push_back(value);
      if (ch == '\r' && in.peek() == '\n') in.get();
      if (ch != ',') return true;
      value.clear();
      closed = false;
    }
    else if (closed) throw std::runtime_error("Unexpected data after quoted CSV field");
    else if (ch == '"' && value.empty()) quoted = true;
    else value += ch;
  }
  if (quoted || !in.eof()) throw std::runtime_error("Incomplete CSV record");
  fields.push_back(value);
  return true;
}

inline std::vector<Row> read_csv(const std::string &path, const Fields &required = {})
{
  std::ifstream in(path);
  Fields header, values;
  if (!in || !read_record(in, header)) throw std::runtime_error("Missing table or header: " + path);
  Row schema;
  for (const auto &key : header)
    if (key.empty() || !schema.emplace(key, "").second)
      throw std::runtime_error("Empty or duplicate CSV field in " + path);
  for (const auto &key : required)
    if (!schema.count(key)) throw std::runtime_error("Missing field " + key + " in " + path);
  std::vector<Row> rows;
  while (read_record(in, values))
  {
    if (values.size() != header.size()) throw std::runtime_error("Wrong field count in " + path);
    Row row;
    for (std::size_t i=0; i<header.size(); ++i) row.emplace(header[i],std::move(values[i]));
    rows.push_back(std::move(row));
  }
  return rows;
}

inline void write_record(std::ostream &out, const Fields &values)
{
  bool first = true;
  for (const auto &s : values)
  {
    if (!first) out << ',';
    first = false;
    if (s.find_first_of(",\"\n\r") == std::string::npos) out << s;
    else
    {
      out << '"';
      for (char ch : s) { if (ch=='"') out << '"'; out << ch; }
      out << '"';
    }
  }
  out << '\n';
}

inline void write_csv(const std::string &path, const Fields &names, const std::vector<Row> &rows)
{
  namespace fs = std::filesystem;
  const auto parent = fs::path(path).parent_path();
  if (!parent.empty()) fs::create_directories(parent);
  if (fs::is_symlink(path)) throw std::runtime_error("Refusing to replace symlink: " + path);
  const auto draft = path + ".tmp." + std::to_string(getpid());
  try
  {
    std::ofstream out;
    out.exceptions(std::ios::failbit | std::ios::badbit);
    out.open(draft);
    write_record(out,names);
    for (const auto &row : rows)
    {
      Fields values;
      for (const auto &key : names)
      {
        auto it = row.find(key);
        values.push_back(it == row.end() ? "" : it->second);
      }
      write_record(out,values);
    }
    out.close();
    fs::rename(draft,path);
  }
  catch (...) { std::error_code ec; fs::remove(draft,ec); throw; }
}
}
