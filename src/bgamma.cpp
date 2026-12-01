#include "bgamma.hpp"

#include <algorithm>
#include <cmath>
#include <exception>

#include <boost/math/distributions/gamma.hpp>

bool fit_gamma_mom(const vec<double>& sample_v, gamma_cfg_t& cfg, size_t min_samples)
{
  cfg = {};
  if (sample_v.size() < min_samples) return false;

  const double n = static_cast<double>(sample_v.size());
  double mean = 0.0;
  for (const double x : sample_v)
    mean += x;
  mean /= n;
  if (!(mean > 0.0)) return false;

  double var = 0.0;
  for (const double x : sample_v) {
    const double dx = x - mean;
    var += dx * dx;
  }
  var /= n - 1.0;
  if (!(var > 0.0)) return false;

  cfg.shape = (mean * mean) / var;
  cfg.scale = var / mean;
  return std::isfinite(cfg.shape) && std::isfinite(cfg.scale) && cfg.shape > 0.0 && cfg.scale > 0.0;
}

namespace {
  struct suff_t
  {
    double n = 0.0;
    double sum = 0.0;
    double sum_log = 0.0;
  };

  suff_t suff(const vec<double>& v)
  {
    suff_t s;
    s.n = static_cast<double>(v.size());
    for (const double x : v) {
      s.sum += x;
      s.sum_log += std::log(x);
    }
    return s;
  }

  double loglik(const suff_t& s, double shape, double scale)
  {
    if (!(shape > 0.0) || !(scale > 0.0)) return ninf();
    return ((shape - 1.0) * s.sum_log) - (s.sum / scale) - (s.n * (std::lgamma(shape) + (shape * std::log(scale))));
  }

  double ml_shape(const suff_t& s)
  {
    const double k = std::log(s.sum / s.n) - (s.sum_log / s.n);
    if (!(k > 0.0) || !std::isfinite(k)) return nanx();
    double lo = 1e-3;
    double hi = 1e6;
    for (int it = 0; it < 60; ++it) {
      const double mid = std::sqrt(lo * hi);
      if ((std::log(mid) - boost::math::digamma(mid)) > k)
        lo = mid;
      else
        hi = mid;
    }
    return std::sqrt(lo * hi);
  }
}

double gamma_quantile(const gamma_cfg_t& cfg, double p)
{
  if (cfg.p0 > 0.0 && !(p > cfg.p0)) return cfg.d_floor;
  const boost::math::gamma_distribution<double> gamma(cfg.shape, cfg.scale);
  return boost::math::quantile(gamma, (p - cfg.p0) / (1.0 - cfg.p0));
}

double gamma_cdf(const gamma_cfg_t& cfg, double d)
{
  if (cfg.p0 > 0.0 && !(d > cfg.d_floor)) return cfg.p0;
  const boost::math::gamma_distribution<double> gamma(cfg.shape, cfg.scale);
  return cfg.p0 + ((1.0 - cfg.p0) * boost::math::cdf(gamma, d));
}

double gamma_pvalue(double d, const gamma_cfg_t& cfg)
{
  if (!is_valid_distance(d) || !(cfg.shape > 0.0) || !(cfg.scale > 0.0)) return nanx();
  if (!std::isfinite(cfg.shape) || !std::isfinite(cfg.scale)) return nanx();

  double cdf = nanx();
  try {
    cdf = gamma_cdf(cfg, d);
  } catch (const std::exception&) {
    return nanx();
  }
  if (!std::isfinite(cdf)) return nanx();

  return std::clamp(2.0 * std::min(cdf, 1.0 - cdf), 0.0, 1.0);
}

bool fit_gamma_ml(const vec<double>& sample_v, gamma_cfg_t& cfg, size_t min_samples, double d_floor)
{
  cfg = {};
  if (sample_v.empty()) return false;

  cfg.d_floor = std::isfinite(d_floor) ? d_floor : sample_v.front();
  const double floor_tol = 1e-12 * std::max(1.0, std::abs(cfg.d_floor));
  const size_t n_at =
    static_cast<size_t>(std::upper_bound(sample_v.begin(), sample_v.end(), cfg.d_floor + floor_tol) - sample_v.begin());
  cfg.p0 = static_cast<double>(n_at) / static_cast<double>(sample_v.size());
  const size_t n_above = sample_v.size() - n_at;
  if (n_above < min_samples) return false;

  const vec<double> cont(sample_v.begin() + static_cast<std::ptrdiff_t>(n_at), sample_v.end());
  gamma_cfg_t mom_cfg;
  if (!fit_gamma_mom(cont, mom_cfg, min_samples)) return false;
  cfg.shape = mom_cfg.shape;
  cfg.scale = mom_cfg.scale;

  const suff_t s = suff(cont);
  const double shape_ml = ml_shape(s);
  if (std::isfinite(shape_ml)) {
    const double scale_ml = (s.sum / s.n) / shape_ml;
    if (loglik(s, shape_ml, scale_ml) > loglik(s, mom_cfg.shape, mom_cfg.scale)) {
      cfg.shape = shape_ml;
      cfg.scale = scale_ml;
      cfg.via_ml = true;
    }
  }
  return std::isfinite(cfg.shape) && std::isfinite(cfg.scale) && cfg.shape > 0.0 && cfg.scale > 0.0;
}
