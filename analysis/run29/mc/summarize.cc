#include "campaign.h"
#include <array>
#include <tuple>

namespace lfmc
{
namespace
{
using Rows = std::vector<Row>;
const Fields species_names{"Kshort","Lambda","LambdaBar"};
const Fields regions{"JC","PC+","PC-","PC"};
const Fields jets{"pt5_inf","pt5_10","pt10_inf"};
const Fields metrics = split_fields("T Covered A Pair M K F Same R XiCharged XiNeutral Other Unknown "
                                    "T_XiCharged T_XiNeutral T_Other T_Unknown R_z_feed_in Xi_z_feed_in",' ');
const auto &edges = lambda_ks_jet::v0_pt_edges;

struct Sum
{
  double w=0, w2=0;
  long long raw=0;
  void add(long long n, double weight)
  {
    w += n*weight;
    w2 += n*weight*weight;
    raw += n;
  }
};
using Sums = std::map<string,Sum>;

double divide(double x,double y) { return y>0 ? x/y : std::numeric_limits<double>::quiet_NaN(); }

Fields columns(const string &extra)
{
  return split_fields("sample fold species region jet bin low high "+extra,' ');
}

Row bin_label(const string &sample,const string &fold,const string &s,const string &region,
              const string &jet,int b)
{
  return {{"sample",sample},{"fold",fold},{"species",s},{"region",region},{"jet",jet},
          {"bin",std::to_string(b)},{"low",number(edges[b])},{"high",number(edges[b+1])}};
}

Row measures(const Sums &sums,Row row)
{
  const auto key="B,"+index(row.at("species"),row.at("region"),row.at("jet"),as_int(row.at("bin")));
  std::map<string,double> n;
  for (const auto &k:metrics)
  {
    auto it=sums.find(key+k);
    Sum sum = it==sums.end() ? Sum{} : it->second;
    n[k]=sum.w;
    row[k]=number(sum.w);
    row["sumw2_"+k]=number(sum.w2);
    if (k=="T" || k=="A" || k=="R") row["neff_"+k]=number(divide(sum.w*sum.w,sum.w2));
  }
  const auto efficiency = [&](const string &label,const string &num,const string &den) {
    if (n.at(num)>n.at(den)+1e-9) throw std::runtime_error("Non-nested counts: "+key+num+"/"+den);
    row[label]=number(divide(n.at(num),n.at(den)));
  };
  efficiency("acceptance","A","T");
  // The all-eta mother denominator T is only for acceptance and total
  // efficiency. Fiducial corrections keep A as their target population.
  const double a=n["A"], pair=n["Pair"], overlap=n["M"];
  if (pair>a+1.e-9 || overlap>std::min(a,pair)+1.e-9)
    throw std::runtime_error("Inconsistent pair or overlap count: "+key);
  const double tr=divide(pair,a);
  row["tracking"]=number(tr);
  const auto sumw2=[&](const string& k) {
    const auto it=sums.find(key+k);
    return it==sums.end()?0.:it->second.w2;
  };
  const double var=sumw2("Pair")+tr*tr*sumw2("A")-2.*tr*sumw2("M");
  row["tracking_error"]=number(a>0 ? std::sqrt(std::max(0.,var))/a : NAN);
  efficiency("selection","F","Pair");
  if (a>0 && pair>0 && n["T"]>0 &&
      std::abs(a/n["T"]*tr*(n["F"]/pair)-n["F"]/n["T"])>1.e-12)
    throw std::runtime_error("Efficiency product mismatch: "+key);
  efficiency("efficiency","F","T");
  efficiency("same_efficiency","Same","A");
  efficiency("purity_bin","Same","R");
  efficiency("coverage","Covered","A");

  const double xi=n["XiCharged"]+n["XiNeutral"], xi_t=n["T_XiCharged"]+n["T_XiNeutral"];
  const double total=n["R"]+xi, other=n["Other"]+n["Unknown"];
  row["xi_truth_fraction"]=number(divide(xi_t,a+xi_t));
  row["primary_fraction"]=number(divide(n["R"],total));
  row["xi_fraction"]=number(divide(xi,total));
  row["unresolved_fraction"]=number(divide(other,total+other));
  row["primary_bin_factor"]=number(a>0 ? divide(a,n["R"]) : NAN);
  row["correction"]=number(a>0 && n["R"]>0 ? divide(a,total) : NAN);
  row["feed_in"]=number(n["R"]-n["Same"]);
  return row;
}

struct Estimate { double truth, corrected; };

void add_closure(const string &sample,const Rows &bins,Rows &out)
{
  using Key=std::tuple<string,string,string,string,int>;
  std::map<Key,const Row*> lookup;
  for (const auto &r:bins)
    lookup[{r.at("fold"),r.at("species"),r.at("region"),r.at("jet"),as_int(r.at("bin"))}]=&r;
  for (const auto &jet:jets)
    for (int b=0;b<int(edges.size())-1;++b)
    {
      auto save=[&](const string &s,const string &region,const Estimate &e) {
        auto row=bin_label(sample,"test",s,region,jet,b);
        row["truth"]=number(e.truth);
        row["corrected"]=number(e.corrected);
        row["closure"]=number(divide(e.corrected,e.truth));
        row["status"]=e.truth>0 && std::isfinite(e.corrected) ? "ok" : "insufficient";
        out.push_back(std::move(row));
      };
      std::map<string,Estimate> sub;
      for (const auto &s:species_names)
      {
        std::map<string,Estimate> cones;
        for (const auto &r:regions)
        {
          const auto &train=*lookup.at({"train",s,r,jet,b});
          const auto &test=*lookup.at({"test",s,r,jet,b});
          const double inclusive=as_double(test.at("R"))+as_double(test.at("XiCharged"))+as_double(test.at("XiNeutral"));
          cones[r]={as_double(test.at("T")),as_double(train.at("correction"))*inclusive};
          save(s,r,cones[r]);
        }
        sub[s]={cones["JC"].truth-cones["PC"].truth/2,cones["JC"].corrected-cones["PC"].corrected/2};
        save(s,"JC-UE",sub[s]);
      }
      const auto &ks=sub["Kshort"], &la=sub["Lambda"], &bar=sub["LambdaBar"];
      save("LambdaSum_over_2Ks","JC-UE",{divide(la.truth+bar.truth,2*ks.truth),
                                         divide(la.corrected+bar.corrected,2*ks.corrected)});
      save("Lambda_over_LambdaBar","JC-UE",{divide(la.truth,bar.truth),divide(la.corrected,bar.corrected)});
    }
}

// Sparse response and all-OS spectra can be large. Stream to the staging directory.
struct Diagnostics
{
  std::ofstream mass,response,qa;
  explicit Diagnostics(const fs::path &dir)
  {
    for (auto *s:{&mass,&response,&qa}) {s->exceptions(std::ios::badbit|std::ios::failbit); *s << std::setprecision(17);}
    mass.open(dir/"mass.csv");
    response.open(dir/"response.csv");
    qa.open(dir/"qa.csv");
    mass << "sample,fold,species,region,jet,bin,mass_bin,low,high,sumw,sumw2,raw\n";
    response << "sample,fold,species,origin,truth_region,truth_jet,truth_bin,reco_region,reco_jet,reco_bin,sumw,sumw2,raw\n";
    qa << "sample,fold,quantity,raw,sumw,sumw2\n";
  }
  void fill(const Sums &sums,const string &group,const string &fold,bool combined)
  {
    using namespace lambda_ks_jet;
    const auto prefix=group+","+fold+",";
    for (const auto &[key,value]:sums)
    {
      if (key[0]=='B'||key[0]=='E') continue;
      const auto items=key.substr(2);
      if (key[0]=='D')
        response << prefix << items << ',' << value.w << ',' << value.w2 << ',' << value.raw << '\n';
      else if (key[0]=='M')
      {
        const bool ks=items.rfind("Kshort,",0)==0;
        const double low=ks?ks_fit_mass_min:lambda_fit_mass_min;
        const double step=((ks?ks_fit_mass_max:lambda_fit_mass_max)-low)/mass_bins;
        const int m=as_int(items.substr(items.rfind(',')+1));
        if (m<0 || m>=mass_bins) throw std::runtime_error("Out-of-range mass bin "+key);
        mass << prefix << items << ',' << low+m*step << ',' << low+(m+1)*step << ','
             << value.w << ',' << value.w2 << ',' << value.raw << '\n';
      }
      else if (!combined && (key[0]=='Q'||key[0]=='L'))
        qa << prefix << (key[0]=='L' ? "lead_" : "") << items << ',' << value.raw << ','
           << value.w << ',' << value.w2 << '\n';
    }
  }
  void close() {mass.close(); response.close(); qa.close();}
};
}

void summarize(const fs::path &dir,const Raw &raw,const Samples &config,const string &label,const Weights &exposure)
{
  Diagnostics diag(dir);
  Rows bins,checks,weights,factors;
  std::ofstream axes(dir/"axes.csv");
  axes.exceptions(std::ios::badbit|std::ios::failbit);
  axes << std::setprecision(17) << "sample,fold,axis,species,region,jet,bin,quantity,raw,sumw,sumw2\n";
  Fields samples,nominal;
  for (const auto &[name,s]:config)
  {
    samples.push_back(name);
    if (s.nominal) nominal.push_back(name);
  }
  samples.push_back(label);
  for (const auto &group:samples)
  {
    const bool combined=group==label;
    const Fields names=combined ? nominal : Fields{group};
    bool paired=true;
    Rows group_bins;
    for (const string fold:{"all","train","test"})
    {
      Sums sums;
      for (const auto &name:names)
      {
        const auto pos=raw.find({name,fold});
        if (pos==raw.end() || !count_of(pos->second,"Q,input")) {paired=false; continue;}
        const auto &c=pos->second;
        const auto &cfg=config.at(name);
        const auto size=count_of(c,"Q,input");
        const auto &lum=exposure.at({name,fold});
        const double weight=1./lum.lumi;
        if (!combined)
          weights.push_back({{"sample",group},{"fold",fold},{"events",std::to_string(size)},
            {"kept",std::to_string(count_of(c,"Q,kept"))},{"sigma_pb",number(size*weight)},{"weight_pb",number(weight)},
            {"low",number(cfg.lo)},{"high",number(cfg.hi)},{"nominal",cfg.nominal?"1":"0"},{"raw_cap",number(cfg.raw_cap)},
            {"above_raw_cap",std::to_string(count_of(c,"Q,above_preliminary_raw_cap"))}});
        for (const auto &[key,n]:c) sums[key].add(n,weight);
      }
      if (sums.empty()) continue;
      diag.fill(sums,group,fold,combined);
      for(const auto &[key,val]:sums) if(key.rfind("E,",0)==0)
        axes<<group<<','<<fold<<','<<key.substr(2)<<','<<val.raw<<','<<val.w<<','<<val.w2<<'\n';
      for (const auto &s:species_names)
      {
        auto fill=[&](const string &r,const string &j) {
          for (int b=0;b<int(edges.size())-1;++b)
          {
            auto row=measures(sums,bin_label(group,fold,s,r,j,b));
            if (r=="JC" || r=="PC") factors.push_back(row);
            group_bins.emplace_back(std::move(row));
          }
        };
        fill("Inclusive","all");
        for (const auto &r:regions) for (const auto &j:jets) fill(r,j);
      }
    }
    if (paired && !group_bins.empty()) add_closure(group,group_bins,checks);
    bins.insert(bins.end(),std::make_move_iterator(group_bins.begin()),std::make_move_iterator(group_bins.end()));
  }
  axes.close();
  diag.close();
  if (bins.empty()) throw std::runtime_error("No completed inputs to aggregate");
  write_csv((dir/"weights.csv").string(),split_fields("sample fold events kept sigma_pb weight_pb low high nominal raw_cap above_raw_cap",' '),weights);
  Fields names=columns("");
  if (names.back().empty()) names.pop_back();
  for (const auto &[key,value]:bins.front())
    if (std::find(names.begin(),names.end(),key)==names.end()) names.push_back(key);
  write_csv((dir/"bins.csv").string(),names,bins);
  write_csv((dir/"factors.csv").string(),columns("T R XiCharged XiNeutral Other Unknown correction neff_T neff_R primary_bin_factor primary_fraction xi_fraction unresolved_fraction"),factors);
  write_csv((dir/"geometric_acceptance.csv").string(),columns("T A acceptance"),bins);
  write_csv((dir/"tracking_efficiency.csv").string(),columns("T Covered coverage Pair A tracking tracking_error"),bins);
  write_csv((dir/"selection_efficiency.csv").string(),columns("T A Pair F R Same selection efficiency same_efficiency purity_bin feed_in"),bins);
  write_csv((dir/"feed_down.csv").string(),columns("A T_XiCharged T_XiNeutral T_Other T_Unknown R XiCharged XiNeutral Other Unknown xi_truth_fraction xi_fraction primary_fraction unresolved_fraction"),bins);
  write_csv((dir/"closure.csv").string(),columns("truth corrected closure status"),checks);
}
}
