#ifndef _BGAMMA_HPP
#define _BGAMMA_HPP

#include "distance.hpp"
#include "types.hpp"

struct gamma_cfg_t
{
  double shape = nanx();
  double scale = nanx();
  double p0 = 0.0;
  double d_floor = nanx();
  bool via_ml = false;
};

bool fit_gamma_mom(const vec<double>& sample_v, gamma_cfg_t& cfg, size_t min_samples);
// sample_v must be sorted in ascending order.
bool fit_gamma_ml(const vec<double>& sample_v, gamma_cfg_t& cfg, size_t min_samples, double d_floor = nanx());
double gamma_quantile(const gamma_cfg_t& cfg, double p);
double gamma_cdf(const gamma_cfg_t& cfg, double d);
double gamma_pvalue(double d, const gamma_cfg_t& cfg);

#endif
