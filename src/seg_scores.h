#ifndef SEG_SCORES_H
#define SEG_SCORES_H

#include <array>
#include <algorithm>
#include <cmath>
#include <limits>
#include "seg_types.h"

namespace seg_scores {
using namespace seg_spatial;
using Scores = std::array<double, MeasureCount>;
using Selection = std::array<bool, MeasureCount>;
constexpr double pi = 3.1415926535897932384626433832795;

inline double seg_entropy_term(double p) {
  return p > 0 ? -p * std::log(p) : 0.0;
}

// E, I, G, Delta evaluated together. Logarithms serve both E and G.
// K is the number of positive regional shares, prepared once per analysis.
template<class Local, class Regional>
inline Scores seg_local_scores(const Local& p, const Regional& P,
                           const Selection& selected, int K) {
  Scores a{};
  double log_product = 0;
  double product = 1;
  bool zero_product = false;
  for (std::size_t g = 0; g < p.size(); ++g) {
    const double pg = p[g];
    const bool in_root = selected[Root] && P[g] > 0;
    const double log_p = pg > 0 && (selected[Information] || (in_root && K != 2)) ?
      std::log(pg) : 0.0;
    if (selected[Information]) a[Information] -= pg * log_p;
    if (selected[Diversity]) a[Diversity] += pg * (1 - pg);
    if (selected[Dissimilarity]) a[Dissimilarity] += std::abs(pg - P[g]);
    if (in_root) {
      zero_product = zero_product || pg <= 0;
      if(K == 2) product *= pg;
      else log_product += log_p;
    }
  }
  if (selected[Root] && K > 0 && !zero_product)
    // The two-factor geometric mean has an exact square-root evaluation.
    a[Root] = K == 2 ? std::sqrt(product) : std::exp(log_product / K);
  return a;
}

template<class Vector>
inline double seg_E(const Vector& p) {
  double out = 0;
  for (double pg : p) out += seg_entropy_term(pg);
  return out;
}

template<class Vector>
inline double seg_I(const Vector& p) {
  double out = 0;
  for (double pg : p) out += pg * (1 - pg);
  return out;
}

template<class Local, class Regional>
inline double seg_G(const Local& p, const Regional& P, int K) {
  Selection selected{};
  selected[Root] = true;
  return seg_local_scores(p, P, selected, K)[Root];
}

template<class Vector>
inline Scores seg_index_normalizers(const Vector& P, int K, const Selection& selected) {
  Scores out{};
  if (selected[Information]) out[Information] = seg_E(P);
  if (selected[Diversity] || selected[Dissimilarity]) {
    out[Diversity] = seg_I(P);
    out[Dissimilarity] = 2 * out[Diversity];
  }
  if (selected[Root] && K > 1) out[Root] = seg_G(P, P, K);
  return out;
}

// Ordered scores use binary variation at each cumulative threshold.
inline Scores seg_cdf_scores(double C, const Selection& selected) {
  C = std::clamp(C, 0.0, 1.0);
  Scores a{};
  if (selected[Information]) a[Information] = seg_entropy_term(C) + seg_entropy_term(1-C);
  if (selected[Diversity]) a[Diversity] = C*(1-C);
  if (selected[Root]) a[Root] = 2*std::sqrt(C*(1-C));
  return a;
}

inline double seg_cdf_score(double C, int family) {
  Selection selected{};
  selected[family] = true;
  return seg_cdf_scores(C, selected)[family];
}

// Integral from 0 to c of seg_E((u, 1-u)); symmetry stabilizes the endpoints.
inline double seg_entropy_antiderivative(double p) {
  if (p <= 0.0) return 0.0;
  if (p >= 1.0) return 0.5;
  if (p > 0.5) return 0.5 - seg_entropy_antiderivative(1.0-p);
  if (p < 0.1) {
    double out = p*p * (0.75 - 0.5*std::log(p));
    double term = p*p*p;
    for (int n=2; n<30; ++n) {
      out -= term / (double(n)*(n-1)*(n+1));
      term *= p;
    }
    return out;
  }
  return (p - p*p*std::log(p) + (1-p)*(1-p)*std::log1p(-p))/2;
}

// Mean ordered score along a linear CDF segment, before rank-width scaling.
inline double seg_mean_linear_score(double a, double b, int family) {
  a = std::max(0.0, std::min(1.0, a));
  b = std::max(a, std::min(1.0, b));
  if (a == b) return seg_cdf_score(a, family);
  if (family == Diversity) return (a+b)/2 - (a*a+a*b+b*b)/3;
  if (a+b > 1.0) { const double old=a; a=1-b; b=1-old; }
  const double width = b-a;
  if (width < 1e-6 * std::max(a, 1e-300)) {
    const double mid=(a+b)/2, d=width/2*std::sqrt(3.0/5.0);
    return (5*seg_cdf_score(mid-d,family)+8*seg_cdf_score(mid,family)+
            5*seg_cdf_score(mid+d,family))/18;
  }
  if (family == Information)
    return (seg_entropy_antiderivative(b)-seg_entropy_antiderivative(a))/width;
  const double ta=std::atan2(std::sqrt(a),std::sqrt(1-a));
  const double tb=std::atan2(std::sqrt(b),std::sqrt(1-b));
  const double dt=std::atan2(std::sqrt(b)*std::sqrt(1-a)-
                           std::sqrt(a)*std::sqrt(1-b),
                           std::sqrt(a*b)+std::sqrt((1-a)*(1-b)));
  const double x=2*dt;
  const double one_minus_sinc = std::abs(x)<0.01 ?
    x*x/6 - std::pow(x,4)/120 + std::pow(x,6)/5040 : 1-std::sin(x)/x;
  const double angle=ta+tb;
  return dt/2 * (2*std::pow(std::sin(angle),2) +
                std::cos(2*angle)*one_minus_sinc)/width;
}


inline Scores seg_integrate_linear_scores(double C_left, double C_right,
    double Q_left, double Q_right, const Selection& selected) {
  Scores a{};
  const double width = Q_right - Q_left;
  if (width <= 0) return a;
  for (int f : {Information, Diversity, Root}) if (selected[f])
    a[f] = width * seg_mean_linear_score(C_left, C_right, f);
  return a;
}

inline void seg_add_scores(Scores& out, const Scores& a) {
  for (int f : {Information, Diversity, Root, Dissimilarity}) out[f] += a[f];
}
// Divergence = regional tangent height minus local variation. Precompute
// the height as a linear function of local probability masses, so an exact
// income distribution only visits its own nonzero values.
template<class Vector>
inline std::vector<Scores> seg_tangent(int type, const Vector& P, int K,
    const std::vector<double>& Q, const Vector& z, const Scores& ref, const Selection& starred) {
  const int m = P.size();
  std::vector<Scores> coef(m);
  Scores slope{}, center{};
  for (int g=m-1; g>=0; --g) {
    if (type == Categorical) {
      if (P[g] <= 0) continue;
      if (starred[Information]) coef[g][Information] = -std::log(P[g]);
      if (starred[Diversity]) coef[g][Diversity] = 1-2*P[g];
      if (starred[Root]) coef[g][Root] = ref[Root]/(K*P[g]);
    } else if (type == ContinuousIntervals) {
      // Integration by parts: integral V'(q)(C(q)-q) dq =
      // -sum_g (p_g-P_g) mean_g(V), since C is linear within a bin.
      for (int f : {Information, Diversity, Root})
        if (starred[f]) coef[g][f] = -seg_mean_linear_score(g ? Q[g-1] : 0, Q[g], f);
    } else {
      // Mass at g enters every cumulative share from cutoff g onward.
      const double q = Q[g];
      if (g+1<m && q>0 && q<1) {
        const double w = type == Ordinal ? 1 : z[g+1]-z[g];
        if (starred[Information]) slope[Information] += w*(std::log1p(-q)-std::log(q));
        if (starred[Diversity]) slope[Diversity] += w*(1-2*q);
        if (starred[Root]) slope[Root] += w*(1-2*q)/std::sqrt(q*(1-q));
      }
      coef[g] = slope;
    }
    for (int f : {Information, Diversity, Root}) center[f] += P[g]*coef[g][f];
  }
  for (auto& row : coef)
    for (int f : {Information, Diversity, Root}) row[f] += ref[f]-center[f];
  return coef;
}
} // namespace seg_scores
#endif
