// Verify the independent daughter-level study against the frozen MC tables.
// Usage: ./verify_tracking diagnostics.csv /path/to/tables/bins.csv
// weights.csv must be next to bins.csv. Only fold=all is used.
#include <algorithm>
#include <array>
#include <cmath>
#include <filesystem>
#include <fstream>
#include <iomanip>
#include <iostream>
#include <map>
#include <set>
#include <sstream>
#include <stdexcept>
#include <string>
#include <tuple>
#include <vector>

namespace
{
using std::string;
using Path = std::filesystem::path;
using Row = std::map<string,string>;
using Key = std::tuple<string,string,string,string,int>; // sample, species, region, jet, pT bin
const std::array<string,5> samples = {"MB","Jet5GeV","Jet12GeV","Jet20GeV","Jet8GeV"};
const std::array<string,4> fields = {"A","M","sumw2_A","sumw2_M"};
using Values = std::array<double,4>;
using Table = std::map<Key,Values>;

void require(bool ok, const string& message)
{
  if (!ok) throw std::runtime_error(message);
}

string label(const Key& k)
{
  const auto& [s,h,r,j,b] = k;
  return s+" "+h+" "+r+" "+j+" bin "+std::to_string(b);
}

// All three files are plain comma-separated records with no quoted fields.
std::vector<string> split(string line)
{
  if (!line.empty() && line.back()=='\r') line.pop_back();
  std::vector<string> out;
  size_t start=0;
  for (;;)
  {
    const auto end=line.find(',',start);
    out.emplace_back(line.substr(start,end-start));
    if (end==string::npos) break;
    start=end+1;
  }
  return out;
}

template<class F> void read_csv(const Path& file, F visit)
{
  std::ifstream in(file);
  string line;
  require(bool(std::getline(in,line)),"Cannot read "+file.string());
  const auto header=split(line);
  require(std::set<string>(header.begin(),header.end()).size()==header.size(),"Duplicate column in "+file.string());
  size_t number=1;
  try
  {
    Row row;
    while (std::getline(in,line))
    {
      ++number;
      if (line.empty() || line=="\r") continue;
      const auto cols=split(line);
      require(cols.size()==header.size(),"Wrong column count");
      for (size_t i=0;i<cols.size();++i) row[header[i]]=cols[i];
      visit(row);
    }
    require(in.eof(),"Read error");
  }
  catch (const std::exception& e)
  {
    throw std::runtime_error(file.string()+":"+std::to_string(number)+": "+e.what());
  }
}

double value(const Row& row, const string& name)
{
  const auto& text=row.at(name);
  size_t used=0;
  const double v=std::stod(text,&used);
  require(used==text.size() && std::isfinite(v),"Invalid "+name+" = "+text);
  return v;
}

void compare(double x, double expected, const string& what, bool exact=false)
{
  // Integer counts must agree exactly. Relative tolerance is only for sums of weights.
  if (x==expected || (!exact && std::abs(x-expected)<=2e-10*std::abs(expected))) return;
  std::ostringstream os;
  os << std::setprecision(17) << what << " expected " << expected << ", got " << x;
  throw std::runtime_error(os.str());
}

void compare(const Values& actual, const Values& expected, const Key& k)
{
  for (size_t i=0;i<fields.size();++i)
    compare(actual[i],expected[i],label(k)+" "+fields[i],std::get<0>(k)!="weighted");
}

Values get(const Table& t, const Key& k)
{
  const auto it=t.find(k);
  require(it!=t.end(),"Missing row "+label(k));
  return it->second;
}

void add(Values& sum, const Values& row, double w=1)
{
  for (size_t i=0;i<fields.size();++i) sum[i]+=row[i]*(i<2 ? w : w*w);
}

Key key(const Row& row)
{
  const double b=value(row,"bin");
  require(b>=-1 && b<=7 && std::trunc(b)==b,"Invalid V0 pT bin");
  return {row.at("sample"),row.at("species"),row.at("region"),row.at("jet"),int(b)};
}

Values counts(const Row& row)
{
  Values v{};
  for (size_t i=0;i<v.size();++i)
  {
    v[i]=value(row,fields[i]);
    require(v[i]>=0,"Negative "+fields[i]);
  }
  require(v[1]<=v[0] && v[3]<=v[2],"M exceeds A");
  return v;
}

Table reference(const Path& bins)
{
  std::map<string,double> weights;
  read_csv(bins.parent_path()/"weights.csv",[&](const Row& row) {
    if (row.at("fold")!="all") return;
    const string& s=row.at("sample");
    const double n=value(row,"events"), w=value(row,"weight_pb");
    require(n>0 && w>0 && std::trunc(n)==n,"Bad input exposure for "+s);
    compare(w,value(row,"sigma_pb")/n,s+" weight");
    require(row.at("nominal")==(s=="Jet8GeV" ? "0":"1"),"Bad stitching flag for "+s);
    require(weights.emplace(s,w).second,"Duplicate weight for "+s);
  });
  require(weights.size()==samples.size(),"Expected five Run 28 samples");
  for (const auto& s:samples) require(weights.count(s),"Missing weight for "+s);

  // Each individual sample in bins.csv is stored as sums of weights in pb.
  // Recover its integer counts before forming any combined reference.
  Table expected;
  bool exclusive=false;
  read_csv(bins,[&](const Row& row) {
    if (row.at("fold")!="all") return;
    Key k=key(row);
    auto& s=std::get<0>(k);
    Values v=counts(row);
    require(std::get<4>(k)>=0,"Unexpected integrated row in bins.csv");
    if (s=="preview") s="weighted";
    else
    {
      const double w=weights.at(s);
      for (int i=0;i<2;++i)
      {
        const double raw=std::round(v[i]/w);
        compare(v[i],raw*w,label(k)+" "+fields[i]);
        compare(v[i+2],raw*w*w,label(k)+" "+fields[i+2]);
        v[i]=v[i+2]=raw;
      }
    }
    exclusive |= std::get<3>(k)=="pt5_10";
    require(expected.emplace(k,v).second,"Duplicate reference "+label(k));
  });

  // The compact report export contains the nested thresholds only. If needed,
  // derive the exclusive interval by subtracting integer counts before weighting.
  for (const string h:{"Lambda","LambdaBar","Kshort"})
    for (const string r:{"JC","PC+","PC-","PC","Inclusive"})
      for (const string j:{"pt5_inf","pt10_inf","pt5_10","all"})
      {
        if ((j=="all")!=(r=="Inclusive")) continue;
        for (int b=0;b<8;++b)
        {
          Values raw{},weighted{};
          for (const auto& s:samples)
          {
            const Key k{s,h,r,j,b};
            if (j=="pt5_10")
            {
              auto diff=get(expected,{s,h,r,"pt5_inf",b});
              const auto& high=get(expected,{s,h,r,"pt10_inf",b});
              for (size_t i=0;i<fields.size();++i) diff[i]-=high[i];
              if (!exclusive) expected.emplace(k,diff);
              compare(get(expected,k),diff,k);
            }
            const auto& v=get(expected,k);
            if (r=="PC")
            {
              auto sum=get(expected,{s,h,"PC+",j,b});
              add(sum,get(expected,{s,h,"PC-",j,b}));
              compare(v,sum,k);
            }
            if (s=="Jet8GeV") continue;
            add(raw,v);
            add(weighted,v,weights.at(s));
          }
          const Key k{"weighted",h,r,j,b};
          if (j=="pt5_10" && !exclusive) expected.emplace(k,weighted);
          compare(get(expected,k),weighted,k);
          expected.emplace(Key{"raw",h,r,j,b},raw);
        }
      }
  require(expected.size()==7*3*13*8,"Unexpected reference bin coverage");
  return expected;
}

void verify(const Path& diagnostics, Table expected)
{
  Table nominal,threshold15;
  bool integrated=false;
  read_csv(diagnostics,[&](const Row& row) {
    const auto& axis=row.at("axis");
    if (axis!="total" && axis!="threshold") return;
    const auto k=key(row);
    const double low=value(row,"low"),high=value(row,"high");
    if (axis=="threshold" && low!=15) return;
    require(low==high && (axis!="total" || low==0),"Bad axis for "+label(k));
    const Values v=counts(row);
    double accounted=v[1];
    const bool raw=std::get<0>(k)!="weighted";
    for (const string field:{"none","first_only","second_only","shared_only","weak","missing"})
    {
      const double n=value(row,field);
      require(n>=0 && (!raw || n==std::trunc(n)),"Invalid "+field+" for "+label(k));
      if (field=="missing") require(n==0,"Missing daughter lookup rows in "+label(k));
      accounted+=n;
    }
    compare(accounted,v[0],label(k)+" classification sum",raw);
    integrated |= std::get<4>(k)==-1;
    auto& rows=axis=="total" ? nominal : threshold15;
    require(rows.emplace(k,v).second,"Duplicate "+axis+" row "+label(k));
  });
  if (integrated)
    for (const auto& [k,v]:expected)
    {
      const auto& [s,h,r,j,b]=k;
      if (b>=0) add(expected[{s,h,r,j,-1}],v);
    }
  for (const auto& [k,v]:expected)
  {
    compare(get(nominal,k),v,k);
    compare(get(threshold15,k),v,k);
  }
  require(expected.size()==nominal.size() && expected.size()==threshold15.size(),"Unexpected diagnostic keys");
  const auto& x=get(nominal,{"raw","Lambda","JC","pt5_inf",0});
  const auto& y=get(nominal,{"weighted","Lambda","JC","pt5_inf",0});
  std::cout << std::setprecision(12)
            << "PASS: " << expected.size() << " nominal rows and " << expected.size()
            << " threshold=15 rows. A, M and squared weights agree with the Run 28 reference.\n"
            << "Lambda JC pt5_inf bin 0: A=" << x[0] << " M=" << x[1]
            << "  weighted A=" << y[0] << " M=" << y[1];
  if (y[0]>0) std::cout << "  weighted M/A=" << y[1]/y[0];
  std::cout << '\n';
}
}

int main(int argc, char** argv)
try
{
  if (argc!=3) throw std::runtime_error("Usage: verify_tracking diagnostics.csv /path/to/tables/bins.csv");
  verify(argv[1],reference(argv[2]));
  return 0;
}
catch (const std::exception& error)
{
  std::cerr << "Tracking verification failed: " << error.what() << '\n';
  return 1;
}
