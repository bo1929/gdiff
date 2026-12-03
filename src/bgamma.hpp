#ifndef _BGAMMA_HPP
#define _BGAMMA_HPP

#include "distance.hpp"
#include "types.hpp"

// A gamma model with a hurdle at both ends of the estimable distance range:
// a point mass p0 at d_floor, a point mass p1 at d_ceiling, and a gamma fitted to
// the values strictly in between. The continuous part is truncated to the interval,
// so the two masses and the gamma together form one distribution.
struct gamma_cfg_t
{
  double shape = nanx();
  double scale = nanx();
  double p0 = 0.0;
  double p1 = 0.0;
  double d_floor = nanx();
  double d_ceiling = nanx();
  bool via_ml = false;
};

// Plain method-of-moments gamma fit; only shape and scale are set (the hurdle
// fields stay NaN, so the distribution functions reject the result).
bool fit_gamma_mom(const vec<double>& sample_v, gamma_cfg_t& cfg, size_t min_samples);

// sample_v must be sorted in ascending order. Values at or below d_floor become p0,
// values at or above d_ceiling become p1, and the gamma is fitted to the rest. A missing
// d_floor defaults to the sample minimum; a missing d_ceiling means no right hurdle.
bool fit_gamma_ml(const vec<double>& sample_v,
                  gamma_cfg_t& cfg,
                  size_t min_samples,
                  double d_floor = nanx(),
                  double d_ceiling = nanx());

double gamma_quantile(const gamma_cfg_t& cfg, double p);
double gamma_cdf(const gamma_cfg_t& cfg, double d);
// P(D <= d) and P(D >= d). At the floor the lower tail jumps to p0; at and above
// the ceiling the upper tail is p1, the right-hurdle mass.
double gamma_tail_low(const gamma_cfg_t& cfg, double d);
double gamma_tail_high(const gamma_cfg_t& cfg, double d);
double gamma_pvalue(double d, const gamma_cfg_t& cfg);

#endif
