#include <RcppArmadillo.h>
// [[Rcpp::depends(RcppArmadillo, BH)]]
#include <algorithm>
#include <cmath>
#include <limits>
#include <memory>
#include <vector>
#include <numeric>
#include "seg_neighbors.h"
#include "seg_euclidean.h"
#include "seg_graph.h"
#include "seg_grid.h"
#include "seg_scores.h"

using namespace Rcpp;
using namespace seg_spatial;
using namespace seg_scores;

namespace {
double seg_bounded_probability(double value, std::size_t terms, const char* quantity) {
  // Allow accumulated floating-point error, scaled by the contributing terms.
  const double roundoff = 8 * std::numeric_limits<double>::epsilon() *
    std::max(1.0, static_cast<double>(terms));
  if(!std::isfinite(value))
    stop("%s produced a non-finite probability", quantity);
  if(value < -roundoff || value > 1 + roundoff)
    stop("%s probability %.17g is outside [0, 1] beyond the roundoff allowance %.3g",
         quantity, value, roundoff);
  return std::clamp(value, 0.0, 1.0);
}

struct IndexFamily {
  Selection active;
  bool dispersion, divergence;
  arma::mat A;
  arma::cube A_pair;
  List scores, pair_scores, contributions, pair_contributions;

  IndexFamily(Selection use, int bands, int pairs, bool experienced, bool starred)
    : active(use), dispersion(experienced), divergence(starred),
      A(bands,MeasureCount,arma::fill::zeros),
      A_pair(pairs,MeasureCount,bands,arma::fill::zeros) {}
};

const char* keys[MeasureCount] = {"p", "h", "r", "d", "s"};
const char* measures[MeasureCount] = {"exposure","information","diversity","dissimilarity","square_root"};

struct VariableAnalysis {
  // N: focal counts; T_i: focal masses; P: regional category shares.
  // Q: regional CDF; p: current local shares; A: sum_i T_i * a_i by band.
  int type, M, n_reporting_groups, n_bands;
  NumericMatrix N_input;
  NumericMatrix group_fractions;
  arma::mat N;
  IntegerVector code, exposure_map, flags, env_map;
  IntegerVector split_intervals;
  // Site membership preserves exact values and high-cardinality categories.
  IntegerVector site_offsets, site_codes;
  NumericVector site_mass;
  NumericVector T_i, P, z, env_probs;
  int env_type, env_columns;
  bool continuous, env_mean;
  CharacterVector labels;
  std::vector<double> Q;
  double T;
  Scores normalizers{};
  Selection selected{}, starred{};
  int K=0;
  std::vector<IndexFamily> families_to_score;
  arma::mat experienced, pair_mean, reporting_mass;
  std::vector<Scores> tangent;
  std::vector<NumericMatrix> d_shares;
  bool reuse_env=false, need_divergence=false, need_overall=false;
  arma::cube exposure_acc;
  arma::cube rank_acc;
  std::vector<double> P_reporting;
  std::vector<std::pair<int,int>> pairs;
  List environments;
  List interpolation;
  bool keep_env, indices, overall, pairwise;
  std::vector<bool> empty;
  NumericVector knn_target, knn_min, knn_max, radius_min, radius_max;
  bool has_knn = false;
  int local_environment_count = 0;
  bool keep_scores, keep_contributions;
  std::vector<Scores> pair_normalizers;

  VariableAnalysis(List config, int n, int b, bool store, bool calculate, bool calculate_overall,
                   bool pair, bool store_scores, bool store_contributions, bool spatial)
    : type(as<int>(config["type"])), n_bands(b),
      N_input(as<NumericMatrix>(config["counts"])),
      group_fractions(config["group_fractions"]),
      N(N_input.begin(), N_input.nrow(), N_input.ncol(), false),
      code(config["code"]), exposure_map(config["exposure_map"]),
      flags(config["flags"]), T_i(config["mass"]), P(config["shares"]),
      z(config["z"]), continuous(type==ContinuousIntervals || type==ContinuousExact),
      labels(config["exposure_labels"]),
      environments(store ? b : 0),
      interpolation(store && group_fractions.nrow()>0 ? b : 0),
      keep_env(store), indices(calculate), overall(calculate_overall),
      pairwise(pair), empty(b,false),
      knn_target(b), knn_min(b,R_PosInf), knn_max(b,0.0),
      radius_min(b,R_PosInf), radius_max(b,0.0),
      keep_scores(store_scores), keep_contributions(store_contributions)
  {
    env_map = as<IntegerVector>(config["env_map"]);
    env_probs = as<NumericVector>(config["env_probs"]);
    env_type = as<int>(config["env_type"]);
    env_columns = as<int>(config["env_columns"]);
    env_mean = as<bool>(config["env_mean"]);
    split_intervals = as<IntegerVector>(config["split_intervals"]);
    if (config.containsElementNamed("site_offsets")) {
      site_offsets = as<IntegerVector>(config["site_offsets"]);
      site_codes = as<IntegerVector>(config["site_codes"]);
      site_mass = as<NumericVector>(config["site_mass"]);
    }
    M=P.size(); n_reporting_groups=labels.size();
    Selection ordinary{};
    for (int f = 0; f < MeasureCount; ++f) {
      ordinary[f] = flags[f] & 1;
      starred[f] = flags[f] & 2;
      selected[f] = ordinary[f] || starred[f];
    }
    P_reporting.assign(n_reporting_groups, 0.0);
    for (int g=0; g<M; ++g) {
      seg_add_group_mass(P_reporting,g,P[g]);
    }
    T=std::accumulate(T_i.begin(),T_i.end(),0.0);
    double cumulative=0;
    for(int g=0;g<M;++g) {
      cumulative+=P[g]; Q.push_back(std::min(1.0,cumulative));
      if(P[g]>0) ++K;
    }
    if(M) Q.back()=1.0;
    const bool scoring = (indices || keep_scores || keep_contributions) &&
      (selected[Information] || selected[Diversity] || selected[Root] || selected[Dissimilarity]);

    if(indices && flags[Exposure]) {
      if(continuous && env_type==Quantiles) rank_acc.zeros(n_reporting_groups,env_columns,b);
      else exposure_acc.zeros(n_reporting_groups,n_reporting_groups,b);
    }
    if(scoring && pairwise) {
      const int pair_groups=continuous ? n_reporting_groups : M;
      for(int a=0;a<pair_groups-1;++a) for(int c=a+1;c<pair_groups;++c) {
        pairs.push_back({a,c});
        const double pa = continuous ? P_reporting[a] : P[a];
        const double pc = continuous ? P_reporting[c] : P[c];
        const double sum = pa + pc;
        const std::array<double, 2> P_ab{sum > 0 ? pa/sum : 0,
                                        sum > 0 ? pc/sum : 0};
        pair_normalizers.push_back(seg_index_normalizers(P_ab, pa > 0 && pc > 0 ? 2 : 1, selected));
      }
    }
    if(keep_env) for(int band=0;band<b;++band) {
      environments[band]=NumericMatrix(n,env_columns);
      if(group_fractions.nrow()>0) interpolation[band]=NumericMatrix(n,3);
    }
    const List settings=config["settings"];
    need_overall = overall && scoring && (type==Categorical || selected[Information] ||
      selected[Diversity] || selected[Root]);
    const bool experienced_ref = spatial && as<std::string>(settings["reference"])=="experienced";
    if (need_overall && !experienced_ref) seg_initialize_normalizers();
    // Both families share one local variation score. Only starred indices need a tangent.
    if (scoring && (ordinary[Information] || ordinary[Diversity] || ordinary[Root] || ordinary[Dissimilarity]))
      families_to_score.emplace_back(ordinary,b,pairs.size(),experienced_ref,false);
    if (scoring && (starred[Information] || starred[Diversity] || starred[Root]))
      families_to_score.emplace_back(starred,b,pairs.size(),false,true);
    for (auto& m : families_to_score) {
      if (m.dispersion) {
        if (need_overall) experienced.zeros(M,b);
        if (pairwise) pair_mean.zeros(pairs.size(),b);
        if (selected[Dissimilarity] && ((overall && type==Categorical) || !pairs.empty())) {
          const int groups = continuous ? n_reporting_groups : M;
          // Reuse retained shares. Quantiles cannot recover reporting-group shares.
          reuse_env=store && env_type==Shares && env_columns==groups;
          // For binary groups the complement follows from the first share.
          for (int band=0; band<b; ++band) {
            if (reuse_env) d_shares.emplace_back(as<NumericMatrix>(environments[band]));
            else d_shares.emplace_back(n,groups==2 ? 1 : groups);
          }
        }
      }
      need_divergence |= m.divergence;
      if (m.divergence && need_overall)
        tangent=seg_tangent(type,P,K,Q,z,normalizers,starred);
      if (keep_scores) {
        if (overall) m.scores=seg_allocate_local_output(n,false,m.active);
        if (pairwise) m.pair_scores=seg_allocate_local_output(n,true,m.active);
      }
      if (keep_contributions) {
        if (overall) m.contributions=seg_allocate_local_output(n,false,m.active);
        if (pairwise) m.pair_contributions=seg_allocate_local_output(n,true,m.active);
      }
    }
    if (continuous && !pairs.empty() && (keep_contributions || !d_shares.empty()))
      reporting_mass.zeros(n,n_reporting_groups);
  }

  void seg_initialize_normalizers() {
    if(type == Categorical) normalizers = seg_index_normalizers(P, K, selected);
    else if(type == ContinuousIntervals) {
      normalizers[Information] = 0.5;
      normalizers[Diversity] = 1.0/6;
      normalizers[Root] = pi/4;
    } else for(int g = 0; g < M-1; ++g) {
      const double width = type == Ordinal ? 1.0 : z[g+1]-z[g];
      for(int f : {Information, Diversity, Root}) if (selected[f])
        normalizers[f] += width * seg_cdf_score(Q[g], f);
    }

  }

  List seg_allocate_local_output(int n, bool pair_output, const Selection& active) const {
    List out;
    for(int f : {Information, Diversity, Root, Dissimilarity}) if(active[f]) {
      if (f==Dissimilarity && !pair_output && type!=Categorical) continue;
      List by_band(n_bands);
      for(int b = 0; b < n_bands; ++b) {
        if(pair_output) {
          NumericMatrix values(n, pairs.size());
          std::fill(values.begin(), values.end(), NA_REAL);
          by_band[b] = values;
        } else by_band[b] = NumericVector(n, NA_REAL);
      }
      out[keys[f]] = by_band;
    }
    return out;
  }


  void seg_add_group_mass(std::vector<double>& out, int g, double value) const {
    if(group_fractions.nrow()>0) {
      for(int a=0;a<n_reporting_groups;++a) out[a]+=value*group_fractions(g,a);
    } else if(g<exposure_map.size() && exposure_map[g]>=0) {
      out[exposure_map[g]]+=value;
    }
  }

  double focal(int i,int g) const {
    if (site_offsets.size()) {
      double total=0;
      for(int r=site_offsets[i]; r<site_offsets[i+1]; ++r)
        if(site_codes[r]==g) total+=site_mass[r];
      return total;
    }
    return N.n_rows ? N(i,g) : (code[i]==g ? T_i[i] : 0);
  }


  // Retain only the requested presentation. Index calculations below continue
  // to use the complete p/sparse distribution for this focal row and band.
  std::vector<double> seg_summarize_environment(const std::vector<double>& p,
                         const std::vector<std::pair<int,double>>& sparse,
                         double local, std::size_t neighbors) {
    std::vector<double> summary(env_columns,0.0);
    if(local <= 0) {
      std::fill(summary.begin(),summary.end(),NA_REAL);
      return summary;
    }
    if(env_type==Quantiles) {
      int target=0;
      double cumulative=0, last=NA_REAL;
      const double tolerance=8*std::numeric_limits<double>::epsilon();
      auto add = [&](int g, double share) {
        if(share <= 0) return;
        const double previous=cumulative;
        cumulative+=share;
        last=type==ContinuousIntervals ? Q[g] : z[g];
        while(target<env_probs.size() && env_probs[target]<1 &&
              env_probs[target]<=cumulative+tolerance) {
          if(type==ContinuousIntervals) {
            const double lower=g==0 ? 0 : Q[g-1];
            const double fraction=std::max(0.0,std::min(1.0,
              (env_probs[target]-previous)/share));
            summary[target]=lower+fraction*(Q[g]-lower);
          } else summary[target]=z[g];
          ++target;
        }
      };
      if(type==ContinuousExact) for(const auto& item:sparse) add(item.first,item.second);
      else for(int g=0;g<M;++g) add(g,p[g]);
      while(target<env_probs.size()) summary[target++]=last;
      if(env_mean) {
        double mean=0;
        if(type==ContinuousExact) for(const auto& item:sparse) mean+=item.second*z[item.first];
        else for(int g=0;g<M;++g) mean+=p[g]*z[g];
        summary.back()=mean;
      }
    } else {
      if(group_fractions.nrow()>0) {
        for(int g=0;g<M;++g) seg_add_group_mass(summary,g,p[g]);
      } else if(type==ContinuousExact) {
        for(const auto& item:sparse) {
          const int g=env_map[item.first];
          if(g>=0) summary[g]+=item.second;
        }
      } else for(int g=0;g<M;++g)
        if(env_map[g]>=0) summary[env_map[g]]+=p[g];
    }
    // Grouping normalized probabilities can overshoot an endpoint by roundoff.
    const std::size_t terms = neighbors + std::max(p.size(), sparse.size());
    for(double& value : summary)
      value = seg_bounded_probability(value, terms, "Local summary");
    return summary;
  }

  bool seg_uses_sparse_distribution() const {
    return type == ContinuousExact && N.n_rows == 0;
  }

  void seg_add_neighbor(std::vector<double>& counts, int id, double w) const {
    if (N.n_rows) {
      for (int g = 0; g < M; ++g) counts[g] += w * N(id, g);
    } else if (site_offsets.size()) {
      for(int r=site_offsets[id]; r<site_offsets[id+1]; ++r)
        counts[site_codes[r]] += w * site_mass[r];
    } else if (code[id] >= 0) counts[code[id]] += w * T_i[id];
  }

  double seg_normalize_distribution(std::vector<double>& p,
      std::vector<std::pair<int,double>>& sparse) const {
    const double local = std::accumulate(p.begin(), p.end(), 0.0);
    if (local > 0) for (double& value : p) value /= local;
    if (type == ContinuousExact)
      for (int g = 0; g < M; ++g) if (p[g] > 0) sparse.push_back({g, p[g]});
    return local;
  }

  double seg_build_local_distribution(const NeighborhoodWeights& c,
      std::vector<double>& p, std::vector<std::pair<int,double>>& sparse) const {
    double local=0;
    if (seg_uses_sparse_distribution()) {
      sparse.reserve(c.ids.size());
      for(std::size_t a=0;a<c.ids.size();++a) {
        const int id=c.ids[a];
        if (site_offsets.size()) {
          for (int r=site_offsets[id]; r<site_offsets[id+1]; ++r) {
            const double w=c.weights[a]*site_mass[r];
            if(w>0) sparse.push_back({site_codes[r],w});
          }
        } else {
          const int g=code[id];
          const double w=c.weights[a]*T_i[id];
          if(g>=0 && w>0) sparse.push_back({g,w});
        }
      }
      std::sort(sparse.begin(),sparse.end(),[](const std::pair<int,double>& a,
                 const std::pair<int,double>& b){return a.first<b.first;});
      std::size_t end=0;
      for(const auto& item:sparse) {
        if(end>0 && sparse[end-1].first==item.first) sparse[end-1].second+=item.second;
        else sparse[end++]=item;
      }
      sparse.resize(end);
      for(const auto& item:sparse) local+=item.second;
      if(local>0) for(auto& item:sparse) item.second/=local;
    } else {
      p.assign(M,0);
      for (std::size_t a = 0; a < c.ids.size(); ++a)
        seg_add_neighbor(p, c.ids[a], c.weights[a]);
      local = seg_normalize_distribution(p, sparse);
    }
    return local;
  }

  Scores seg_categorical_scores(const std::vector<double>& p) const {
    return seg_local_scores(p, P, selected, K);
  }

  Scores seg_ordinal_scores(const std::vector<double>& p) const {
    Scores a_i{};
    double C = 0;
    for(int g = 0; g < M-1; ++g) {
      C = std::min(1.0, C+p[g]);
      seg_add_scores(a_i, seg_cdf_scores(C, selected));
    }
    return a_i;
  }

  Scores seg_integrate_step_scores(double C, double z_left, double z_right) const {
    Scores a = seg_cdf_scores(C, selected);
    const double width = z_right-z_left;
    for(int f : {Information, Diversity, Root}) a[f] *= width;
    return a;
  }

  Scores seg_continuous_scores(const std::vector<double>& p,
                          const std::vector<std::pair<int,double>>& p_sparse) const {
    Scores a_i{};
    double C = 0, previous = 0;
    if(type == ContinuousExact) {
      for(const auto& item : p_sparse) {
        const double next = z[item.first];
        seg_add_scores(a_i, seg_integrate_step_scores(C, previous, next));
        C = std::min(1.0, C+item.second);
        previous = next;
      }
    } else {
      double Q_left = 0;
      for(int g = 0; g < M; ++g) {
        C = std::min(1.0, C+p[g]);
        seg_add_scores(a_i, seg_integrate_linear_scores(previous, C, Q_left, Q[g], selected));
        previous = C;
        Q_left = Q[g];
      }
    }
    return a_i;
  }

  // Contributions use their final denominator only after all sites are known.
  // Until then their output buffers hold the corresponding unscaled scores.
  void seg_record(int i, int b, double weight, const Scores& local,
                  const Scores& height, int pair=-1) {
    for (auto& m : families_to_score) {
      List& scores = pair<0 ? m.scores : m.pair_scores;
      List& contributions = pair<0 ? m.contributions : m.pair_contributions;
      for (int f : {Information, Diversity, Root, Dissimilarity}) {
        if (!m.active[f] || (f==Dissimilarity && (m.dispersion || (pair<0 && type!=Categorical)))) continue;
        const double value = m.divergence && f!=Dissimilarity ? height[f]-local[f] : local[f];
        if (indices && weight>0) {
          if (pair<0) m.A(b,f)+=weight*value;
          else m.A_pair(pair,f,b)+=weight*value;
        }
        if (keep_scores || keep_contributions) {
          const R_xlen_t pos = i + (pair<0 ? 0 : T_i.size()*pair);
          if (keep_scores) {
            List bands=scores[keys[f]];
            NumericVector values=bands[b];
            values[pos]=value;
          }
          if (keep_contributions) {
            List bands=contributions[keys[f]];
            NumericVector values=bands[b];
            values[pos]=value;
          }
        }
      }
    }
  }

  void seg_process_neighborhood(int i,int band,const NeighborhoodWeights& c) {
    if(c.knn && T_i[i]>0) {
      has_knn=true;
      knn_target[band]=c.target;
      knn_min[band]=std::min(knn_min[band],c.population);
      knn_max[band]=std::max(knn_max[band],c.population);
      radius_min[band]=std::min(radius_min[band],c.radius);
      radius_max[band]=std::max(radius_max[band],c.radius);
    }
    std::vector<double> p;
    std::vector<std::pair<int,double>> sparse;
    const double local = seg_build_local_distribution(c, p, sparse);
    seg_process_distribution(i, band, p, sparse, local, c.ids.size());
  }

  void seg_process_counts(int i, int band, std::vector<double> p,
                          std::size_t neighbors) {
    std::vector<std::pair<int,double>> sparse;
    const double local = seg_normalize_distribution(p, sparse);
    seg_process_distribution(i, band, p, sparse, local, neighbors);
  }

  void seg_process_distribution(int i, int band, const std::vector<double>& p,
      const std::vector<std::pair<int,double>>& sparse, double local,
      std::size_t neighbors) {
    ++local_environment_count;
    std::vector<double> summary;
    if(keep_env && group_fractions.nrow()>0) {
      NumericMatrix diagnostic=interpolation[band];
      double apportioned=0;
      for(int g:split_intervals) apportioned+=p[g];
      diagnostic(i,0)=local>0 ? p.front() : NA_REAL;
      diagnostic(i,1)=local>0 ? p.back() : NA_REAL;
      diagnostic(i,2)=local>0 ?
        seg_bounded_probability(apportioned, p.size(), "Interpolation share") : NA_REAL;
    }
    const bool need_scores = indices || keep_scores || keep_contributions;
    if(keep_env || (need_scores && continuous &&
                    (flags[Exposure] || (pairwise && env_type==Shares)))) {
      summary=seg_summarize_environment(p,sparse,local,neighbors);
      if(keep_env) {
        NumericMatrix env=environments[band];
        for(int j=0;j<env_columns;++j) env(i,j)=summary[j];
      }
    }
    if(!need_scores || (T_i[i]<=0 && !keep_scores && !keep_contributions)) return;
    if(local<=0) {
      if(T_i[i]>0) empty[band]=true;
      if (!reuse_env && !d_shares.empty()) d_shares[band](i,0)=NA_REAL;
      return;
    }
    if(need_overall) {
      const Scores a_i = type == Categorical ? seg_categorical_scores(p) :
        type == Ordinal ? seg_ordinal_scores(p) : seg_continuous_scores(p, sparse);
      Scores height{};
      if (experienced.n_elem || !tangent.empty()) {
        auto add = [&](int g, double share) {
          if (experienced.n_elem) experienced(g,band)+=T_i[i]*share;
          if (!tangent.empty()) for (int f : {Information,Diversity,Root})
            if (starred[f]) height[f]+=share*tangent[g][f];
        };
        if (type==ContinuousExact) {
          for (const auto& item : sparse) add(item.first,item.second);
        } else for (int g=0;g<M;++g) add(g,p[g]);
      }
      seg_record(i,band,T_i[i],a_i,height);
    }
    std::vector<double> local_group, focal_group;
    if(flags[Exposure] || (pairwise && continuous)) {
      local_group.assign(n_reporting_groups,0); focal_group.assign(n_reporting_groups,0);
      // Observed continuous rows stay sparse; count input already has K columns.
      if(continuous && env_type==Shares) {
        local_group=summary;
      } else if(type==ContinuousExact) {
        for(const auto& item:sparse) {
          seg_add_group_mass(local_group,item.first,item.second);
        }
      } else for(int g=0;g<M;++g) seg_add_group_mass(local_group,g,p[g]);
      if(N.n_rows) {
        for(int g=0;g<M;++g) seg_add_group_mass(focal_group,g,N(i,g));
      } else if(site_offsets.size()) {
        for(int r=site_offsets[i]; r<site_offsets[i+1]; ++r)
          seg_add_group_mass(focal_group,site_codes[r],site_mass[r]);
      } else if(code[i]>=0) seg_add_group_mass(focal_group,code[i],T_i[i]);
      // Regional group totals are prepared once; accumulate focal counts here.
      if(indices && flags[Exposure]) for(int a=0;a<n_reporting_groups;++a) if(focal_group[a]>0) {
        if(continuous && env_type==Quantiles) {
          for(int j=0;j<env_columns;++j) rank_acc(a,j,band)+=focal_group[a]*summary[j];
        } else {
          for(int b=0;b<n_reporting_groups;++b) exposure_acc(a,b,band)+=
            focal_group[a]*(continuous ? summary[b] : local_group[b]);
        }
      }
    }
    if (reporting_mass.n_elem && band==0) for (int g=0;g<n_reporting_groups;++g)
      reporting_mass(i,g)=focal_group[g];
    if (!d_shares.empty() && !reuse_env) {
      NumericMatrix& shares=d_shares[band];
      const auto& group = continuous ? local_group : p;
      for (int g=0;g<shares.ncol();++g) shares(i,g)=group[g];
    }
    if(pairwise) for(std::size_t index=0;index<pairs.size();++index) {
      int a=pairs[index].first,b=pairs[index].second;
      double weight=continuous ? focal_group[a]+focal_group[b] : focal(i,a)+focal(i,b);
      double local_pair=continuous ? local_group[a]+local_group[b] : p[a]+p[b];
      const double pa = continuous ? P_reporting[a] : P[a];
      const double pb = continuous ? P_reporting[b] : P[b];
      if(pa<=0 || pb<=0) continue;
      if(weight<=0 && !keep_scores && !keep_contributions) continue;
      if(local_pair<=0) continue;
      const double u = (continuous ? local_group[a] : p[a])/local_pair;
      const double r = pa/(pa+pb);
      if (pair_mean.n_elem) pair_mean(index,band)+=weight*u;
      const std::array<double,2> p_ab{u,1-u}, P_ab{r,1-r};
      const Scores local_scores=seg_local_scores(p_ab,P_ab,selected,2);
      Scores height{};
      if (need_divergence) {
        const Scores& ref=pair_normalizers[index];
        if (starred[Information]) height[Information]=-u*std::log(r)-(1-u)*std::log1p(-r);
        if (starred[Diversity]) height[Diversity]=ref[Diversity]+2*(1-2*r)*(u-r);
        if (starred[Root]) height[Root]=ref[Root]*0.5*(u/r+(1-u)/(1-r));
      }
      seg_record(i,band,weight,local_scores,height,index);
    }
  }

  Scores seg_experienced_reference(int b) {
    // Normalize once, on the same categories or rank axis as the regional CDF.
    arma::vec mu(experienced.colptr(b),M,false,true);
    mu /= T;
    if (type==Categorical) return seg_index_normalizers(mu,K,selected);
    Scores ref{};
    double previous=0;
    for (int g=0;g<M;++g) {
      const double C = g==M-1 ? 1 : std::min(1.0,previous+mu[g]);
      if (type==ContinuousIntervals) {
        seg_add_scores(ref,seg_integrate_linear_scores(previous,C,g ? Q[g-1] : 0,Q[g],selected));
      } else if (g+1<M) {
        const double width=type==Ordinal ? 1 : z[g+1]-z[g];
        const Scores v=seg_cdf_scores(C,selected);
        for (int f : {Information,Diversity,Root}) ref[f]+=width*v[f];
      }
      previous=C;
    }
    return ref;
  }

  // Only dispersion D needs site shares after the mean is known. Revisit
  // reporting shares, never neighbors, and derive each pair from those shares.
  double seg_finish_index(IndexFamily& m, int b, int f, double denom, double total,
                          int pair=-1) {
    const bool paired=pair>=0;
    const bool deferred=m.dispersion && f==Dissimilarity;
    const bool ratio=!m.divergence && f!=Dissimilarity;
    double sum=paired ? m.A_pair(pair,f,b) : m.A(b,f);
    const bool valid=denom>0 && total>0 && !empty[b];
    if (keep_contributions || deferred) {
      const auto groups = paired ? pairs[pair] : std::make_pair(0,0);
      const int a=groups.first, c=groups.second;
      NumericVector contributions, scores;
      NumericMatrix shares;
      if (keep_contributions) {
        List bands=(paired ? m.pair_contributions : m.contributions)[keys[f]];
        contributions=as<NumericVector>(bands[b]);
      }
      if (deferred) {
        shares=d_shares[b];
        if (keep_scores) {
          List bands=(paired ? m.pair_scores : m.scores)[keys[f]];
          scores=as<NumericVector>(bands[b]);
        }
      }
      const R_xlen_t offset=paired ? pair*T_i.size() : 0;
      for (int i=0;i<T_i.size();++i) {
        const double weight=!paired ? T_i[i] : continuous ?
          reporting_mass(i,a)+reporting_mass(i,c) : focal(i,a)+focal(i,c);
        const R_xlen_t pos=offset+i;
        double score=0;
        if (deferred) {
          if (shares.ncol()==1 && (paired || M==2)) {
            const double mean=paired ? pair_mean(pair,b) : experienced(0,b);
            score=2*std::abs(shares(i,0)-mean);
          } else if (paired) {
            const double mass=shares(i,a)+shares(i,c);
            score=mass>0 && total>0 ? 2*std::abs(shares(i,a)/mass-pair_mean(pair,b)) : NA_REAL;
          } else {
            double mass=0;
            for (int g=0;g<M;++g) {
              score+=std::abs(shares(i,g)-experienced(g,b));
              mass+=shares(i,g);
            }
            if (!(mass>0)) score=NA_REAL;
          }
          if (weight>0) sum+=weight*score;
          if (keep_scores) scores[pos]=score;
        } else score=contributions[pos];
        if (keep_contributions) {
          contributions[pos]=!valid ? NA_REAL : weight==0 ? 0 :
            (weight/total)*(ratio ? 1-score/denom : score/denom);
        }
      }
    }
    if (!valid) return NA_REAL;
    const double value=sum/(total*denom);
    return ratio ? 1-value : value;
  }

  List seg_finalize_family(IndexFamily& m, bool constant) {
    List overall_out, pairwise_out, refs;
    const int groups=continuous ? n_reporting_groups : M;
    std::vector<Scores> reference(n_bands,normalizers);
    if (need_overall && m.dispersion)
      for (int b=0;b<n_bands;++b) reference[b]=seg_experienced_reference(b);

    if (need_overall) for (int f : {Dissimilarity,Diversity,Information,Root}) {
      if (!m.active[f] || (f==Dissimilarity && type!=Categorical)) continue;
      NumericVector out(n_bands), denominators(n_bands);
      for (int b=0;b<n_bands;++b) {
        denominators[b]=constant ? 0 : reference[b][f];
        out[b]=seg_finish_index(m,b,f,denominators[b],T);
      }
      refs[measures[f]]=denominators;
      if (indices) overall_out[keys[f]]=out;
    }

    if (pairwise) for (int f : {Dissimilarity,Diversity,Information,Root}) {
      if (!m.active[f] || !(indices || keep_scores || keep_contributions)) continue;
      List matrices(n_bands);
      for (int b=0;b<n_bands;++b) {
        NumericMatrix out(groups,groups);
        std::fill(out.begin(),out.end(),NA_REAL);
        for (std::size_t j=0;j<pairs.size();++j) {
          const int a=pairs[j].first,c=pairs[j].second;
          const double pa=continuous ? P_reporting[a] : P[a];
          const double pc=continuous ? P_reporting[c] : P[c];
          if (pa<=0 || pc<=0) continue;
          const double total=T*(pa+pc);
          double denom=pair_normalizers[j][f];
          if (m.dispersion) {
            const double u=pair_mean(j,b);
            if (f==Information) denom=seg_entropy_term(u)+seg_entropy_term(1-u);
            else if (f==Root) denom=std::sqrt(u*(1-u));
            else denom=(f==Dissimilarity ? 4 : 2)*u*(1-u);
          }
          out(a,c)=out(c,a)=seg_finish_index(m,b,f,denom,total,j);
        }
        matrices[b]=out;
      }
      if (indices) pairwise_out[keys[f]]=matrices;
    }
    List out=List::create(_["indices"]=List::create(_["overall"]=overall_out,
      _["pairwise"]=pairwise_out),_["normalizers"]=refs);
    if (keep_scores) out["scores"]=List::create(_["overall"]=m.scores,
      _["pairwise"]=m.pair_scores);
    if (keep_contributions) out["contributions"]=List::create(
      _["overall"]=m.contributions,_["pairwise"]=m.pair_contributions);
    return out;
  }

  List seg_finalize_results() {
    List families, exposure, rank_summary;
    CharacterVector status(n_bands);
    const bool constant=type==ContinuousIntervals ? false : K<2;
    for(int b=0;b<n_bands;++b) {
      status[b]=empty[b] ? "empty_environment" : (constant ? "constant" : "ok");
      for (std::size_t j=0;j<pair_mean.n_rows;++j) {
        const auto [a,c]=pairs[j];
        const double mass=continuous ? P_reporting[a]+P_reporting[c] : P[a]+P[c];
        if (mass>0) pair_mean(j,b)=std::clamp(pair_mean(j,b)/(T*mass),0.0,1.0);
      }
    }
    for (auto& m : families_to_score) families[m.divergence ? "starred" : "ordinary"]=seg_finalize_family(m,constant);
    if(indices && flags[Exposure] && continuous && env_type==Quantiles) {
      rank_summary=List(n_bands);
      for(int b=0;b<n_bands;++b) {
        NumericMatrix out(n_reporting_groups,env_columns);
        for(int a=0;a<n_reporting_groups;++a) for(int j=0;j<env_columns;++j)
          out(a,j)=!empty[b] && P_reporting[a]>0 ?
            seg_bounded_probability(rank_acc(a,j,b)/(T*P_reporting[a]),
              T_i.size()+M, "Rank summary") : NA_REAL;
        rank_summary[b]=out;
      }
    } else if(indices && flags[Exposure]) {
      List matrices(n_bands);
      std::vector<double> totals(n_reporting_groups,0);
      for(int a=0;a<n_reporting_groups;++a) totals[a]=P_reporting[a]*T;
      for(int b=0;b<n_bands;++b) {
        NumericMatrix out(n_reporting_groups,n_reporting_groups);
        for(int a=0;a<n_reporting_groups;++a) for(int c=0;c<n_reporting_groups;++c)
          out(a,c)=!empty[b] && totals[a]>0 ?
            seg_bounded_probability(exposure_acc(a,c,b)/totals[a],
              T_i.size()+M, "Exposure") : NA_REAL;
        out.attr("dimnames")=List::create(labels,labels); matrices[b]=out;
      }
      exposure=matrices;
    }
    List knn_summary;
    if(has_knn) knn_summary=List::create(_["requested"]=knn_target,
      _["min_population"]=knn_min,_["max_population"]=knn_max,
      _["min_radius"]=radius_min,_["max_radius"]=radius_max);
    List out = List::create(_["families"]=families, _["exposure"]=exposure,
                        _["env"]=keep_env ? static_cast<SEXP>(environments) : R_NilValue,
                        _["rank_summary"]=rank_summary,
                        _["interpolation"]=interpolation,
                        _["status"]=status,
                        _["knn"]=has_knn ? static_cast<SEXP>(knn_summary) : R_NilValue);
    return out;
  }
};
} // namespace

// [[Rcpp::export(name = ".seg_engine_cpp", rng = false)]]
List seg_engine_cpp(NumericMatrix coords, List variables,
    NumericVector bands, double power, int weighting, bool normalize,
    int neighbors, int search, List network, Nullable<List> grid = R_NilValue,
    bool verbose = false)
{
  const int n=as<NumericVector>(as<List>(variables[0])["mass"]).size(), B=bands.size();
  arma::vec X(coords.begin(),coords.nrow(),false), Y(coords.begin()+coords.nrow(),coords.nrow(),false);
  const double largest=*std::max_element(bands.begin(),bands.end());
  const bool relational=network.size()>0;
  std::unique_ptr<EuclideanSearch> euclidean;
  std::unique_ptr<GraphSearch> graph;
  if(relational) graph.reset(new GraphSearch(network));
  else if (search != Grid && search != NoSearch)
    euclidean.reset(new EuclideanSearch(X,Y,search==Indexed));
  const CharacterVector names=variables.names();
  std::vector<std::unique_ptr<VariableAnalysis>> models;
  for(int v=0;v<variables.size();++v) {
    const List config = variables[v], settings = config["settings"];
    const std::string scope = as<std::string>(settings["scope"]);
    const std::string output = as<std::string>(settings["output"]);
    const int sites = search == NoSearch ? as<NumericVector>(config["mass"]).size() : n;
    models.emplace_back(new VariableAnalysis(config,sites,B,output!="indices",
      output!="localenv",scope!="pairwise",scope!="overall",
      as<bool>(settings["keep_scores"]),as<bool>(settings["keep_contributions"]),
      search!=NoSearch));
  }
  const bool knn = neighbors==PopulationNearest;
  const bool reuse_radius_weights = !knn && B > 1 &&
    (weighting == Unweighted || (!normalize && weighting != Inverse));
  std::unique_ptr<GridSearch> grid_search;
  if (search == Grid) {
    if (grid.isNull()) stop("Grid search requires a prepared grid layout");
    grid_search.reset(new GridSearch(List(grid.get()), X, Y, bands, power,
      weighting, normalize, knn, reuse_radius_weights));
  }
  std::vector<int> band_order(B);
  std::iota(band_order.begin(), band_order.end(), 0);
  if (reuse_radius_weights)
    std::stable_sort(band_order.begin(), band_order.end(),
      [&](int a, int b) { return bands[a] < bands[b]; });
  std::vector<std::size_t> dense, sparse;
  std::vector<std::vector<double>> running_counts;
  if (reuse_radius_weights) {
    for (std::size_t v = 0; v < models.size(); ++v) {
      if (models[v]->seg_uses_sparse_distribution()) sparse.push_back(v);
      else {
        dense.push_back(v);
        running_counts.emplace_back(models[v]->M, 0.0);
      }
    }
  }
  // Identical eligible populations share both the stopping rule and kernels.
  // Views refer to analysis-owned R vectors; no n-by-variable copy is needed.
  std::vector<const double*> eligible;
  std::vector<std::vector<int>> members;
  if(knn) for(int v=0;v<int(models.size());++v) {
    const double* p=models[v]->T_i.begin();
    std::size_t group=0;
    while(group<eligible.size() && !std::equal(p,p+n,eligible[group])) ++group;
    if(group==eligible.size()) { eligible.push_back(p); members.emplace_back(); }
    members[group].push_back(v);
  }
  int focal_searches=0;
  // Conventional cases may contain different units. Each model scores its
  // observed distribution directly, with no spatial candidates or distances.
  double work = n;
  if (search == NoSearch) {
    work = 0;
    for (const auto& model : models) work += model->T_i.size();
  }
  int next_progress = 10;
  double progress_at = std::ceil(work / 10.0);
  auto progress = [&](double completed) {
    while (next_progress <= 100 && completed >= progress_at) {
      Rcout << "Progress: " << next_progress << "%\n";
      next_progress += 10;
      progress_at = std::ceil(work * next_progress / 100.0);
    }
  };
  if (search == NoSearch) {
    NeighborhoodWeights unit;
    unit.ids.resize(1);
    unit.weights.push_back(1.0);
    double completed = 0;
    for (auto& model : models) {
      for (int i = 0; i < model->T_i.size(); ++i) {
        if (i % 256 == 0) checkUserInterrupt();
        unit.ids[0] = i;
        model->seg_process_neighborhood(i, 0, unit);
        if (verbose && ++completed >= progress_at) progress(completed);
      }
    }
  }
  NeighborhoodWeights radius_weights;
  for(int i=0;search != NoSearch && i<n;++i) {
    if(i%256==0) checkUserInterrupt();
    const auto candidates=relational ? graph->find(i,largest,knn,eligible) :
                         grid_search ? grid_search->find(i,largest,knn,eligible) :
                                      euclidean->find(i,largest,knn,eligible);
    ++focal_searches;
    if (knn) {
      for (int b : band_order) {
        for(std::size_t g=0;g<eligible.size();++g) {
          arma::vec T_i(const_cast<double*>(eligible[g]),n,false);
          const NeighborhoodWeights c=seg_population_knn_weights(candidates,T_i,bands[b],power,
                                                  weighting,normalize);
          if(std::abs(c.population-bands[b]) >
             64*std::numeric_limits<double>::epsilon()*bands[b]) {
            const std::string name=as<std::string>(names[members[g][0]]);
            std::string location="focal row "+std::to_string(i+1);
            if(relational) {
              const IntegerVector node=network["node"];
              const CharacterVector labels=network["labels"];
              location+=" (node '"+as<std::string>(labels[node[i]])+"')";
            }
            stop("Variable '%s' cannot reach population %g at %s; reachable eligible population is %g",
                 name.c_str(),bands[b],location.c_str(),c.population);
          }
          for(int v:members[g]) models[v]->seg_process_neighborhood(i,b,c);
        }
      }
    } else if (reuse_radius_weights) {
      // Keep raw counts across bands. Only the sparse rank path needs the
      // weighted prefix; dense analyses score a copy of their running counts.
      for (auto& counts : running_counts) std::fill(counts.begin(), counts.end(), 0.0);
      NeighborhoodWeights prefix;
      std::size_t next = 0;
      for (int b : band_order) {
        while (next < candidates.size() && candidates[next].d <= bands[b]) {
          const auto& nb = candidates[next];
          const double weight = grid_search ? grid_search->fixed_weight(next) :
            seg_weight(nb.d, 1.0, power, weighting);
          ++next;
          for (std::size_t v = 0; v < dense.size(); ++v)
            models[dense[v]]->seg_add_neighbor(running_counts[v], nb.id, weight);
          if (!sparse.empty()) {
            prefix.ids.push_back(nb.id);
            prefix.weights.push_back(weight);
          }
        }
        for (std::size_t v = 0; v < dense.size(); ++v)
          models[dense[v]]->seg_process_counts(i, b, running_counts[v], next);
        for (std::size_t v : sparse)
          models[v]->seg_process_neighborhood(i, b, prefix);
      }
    } else {
      double nearest_positive = std::numeric_limits<double>::infinity();
      if (weighting == Inverse) {
        const auto first = std::upper_bound(candidates.begin(), candidates.end(), 0.0,
          [](double d, const Neighbor& nb) { return d < nb.d; });
        if (first != candidates.end()) nearest_positive = first->d;
      }
      for (int b : band_order) {
        if (grid_search) grid_search->radius_weights(radius_weights, candidates, b, nearest_positive);
        else seg_radius_weights(radius_weights, candidates, bands[b], power, weighting,
                                normalize, nearest_positive);
        for (auto& model : models)
          model->seg_process_neighborhood(i, b, radius_weights);
      }
    }
    // Every model (including every case) has now processed this location.
    if (verbose && i + 1 >= progress_at) progress(i + 1);
  }
  List out(variables.size());
  int local_environments = 0;
  for(int v=0;v<variables.size();++v) {
    out[v]=models[v]->seg_finalize_results();
    local_environments += models[v]->local_environment_count;
  }
  out.attr("names")=variables.attr("names");
  List diagnostics = List::create(_["focal_searches"]=focal_searches,
                                   _["variables"]=variables.size(),
                                   _["local_environments"]=local_environments);
  if (grid_search) diagnostics["grid"] = grid_search->diagnostics();
  return List::create(_["analyses"]=out, _["diagnostics"]=diagnostics);
}
