#include "bgamma.hpp"

#include <algorithm>
#include <cmath>
#include <exception>

#include <boost/math/distributions/gamma.hpp>
#include <boost/math/tools/minima.hpp>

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

  bool mom_values(const vec<double>& v, double& shape, double& scale)
  {
    if (v.empty()) return false;
    const double n = static_cast<double>(v.size());
    double mean = 0.0;
    for (const double x : v)
      mean += x;
    mean /= n;
    if (!(mean > 0.0)) return false;

    double var = 0.0;
    for (const double x : v) {
      const double dx = x - mean;
      var += dx * dx;
    }
    var /= n - 1.0;
    if (!(var > 0.0)) return false;

    shape = (mean * mean) / var;
    scale = var / mean;
    return std::isfinite(shape) && std::isfinite(scale) && shape > 0.0 && scale > 0.0;
  }

  bool untruncated_ml_values(const vec<double>& v, double& shape, double& scale, bool& via_ml)
  {
    double mom_shape = nanx();
    double mom_scale = nanx();
    if (!mom_values(v, mom_shape, mom_scale)) return false;
    shape = mom_shape;
    scale = mom_scale;
    via_ml = false;

    const suff_t s = suff(v);
    const double shape_ml = ml_shape(s);
    if (std::isfinite(shape_ml)) {
      const double scale_ml = (s.sum / s.n) / shape_ml;
      if (loglik(s, shape_ml, scale_ml) > loglik(s, mom_shape, mom_scale)) {
        shape = shape_ml;
        scale = scale_ml;
        via_ml = true;
      }
    }
    return true;
  }

  // Log-likelihood of the interior values under a gamma truncated to (d_floor, d_ceiling).
  double truncated_loglik(const suff_t& s, double shape, double scale, double d_floor, double d_ceiling)
  {
    const double ll = loglik(s, shape, scale);
    if (!std::isfinite(ll)) return ninf();

    double z = nanx();
    try {
      const boost::math::gamma_distribution<double> gamma(shape, scale);
      const double g_floor = boost::math::cdf(gamma, d_floor);
      const double g_ceiling = std::isfinite(d_ceiling) ? boost::math::cdf(gamma, d_ceiling) : 1.0;
      z = g_ceiling - g_floor;
    } catch (const std::exception&) {
      return ninf();
    }
    if (!(z > 0.0) || !std::isfinite(z)) return ninf();
    return ll - (s.n * std::log(z));
  }

  // Fit the truncated gamma by coordinate ascent on log(shape) and log(scale),
  // starting from the better of the moment and untruncated-ML estimates.
  bool
  truncated_ml_values(const vec<double>& v, double d_floor, double d_ceiling, double& shape, double& scale, bool& via_ml)
  {
    double mom_shape = nanx();
    double mom_scale = nanx();
    if (!mom_values(v, mom_shape, mom_scale)) return false;

    const suff_t s = suff(v);
    double best_shape = mom_shape;
    double best_scale = mom_scale;
    double best_ll = truncated_loglik(s, best_shape, best_scale, d_floor, d_ceiling);

    double untr_shape = nanx();
    double untr_scale = nanx();
    bool untr_via_ml = false;
    if (untruncated_ml_values(v, untr_shape, untr_scale, untr_via_ml)) {
      const double ll = truncated_loglik(s, untr_shape, untr_scale, d_floor, d_ceiling);
      if (std::isfinite(ll) && (!std::isfinite(best_ll) || ll > best_ll)) {
        best_shape = untr_shape;
        best_scale = untr_scale;
        best_ll = ll;
      }
    }

    double shape_cur = best_shape;
    double scale_cur = best_scale;
    double ll_cur = best_ll;
    const double log_shape_lo = std::log(1e-3);
    const double log_shape_hi = std::log(1e6);
    const double log_scale_lo = std::log(1e-8);
    const double log_scale_hi = std::log(10.0);

    for (int cycle = 0; cycle < 12; ++cycle) {
      const double before = ll_cur;

      const auto shape_f = [&](double log_shape) {
        const double ll = truncated_loglik(s, std::exp(log_shape), scale_cur, d_floor, d_ceiling);
        return std::isfinite(ll) ? -ll : pinf();
      };
      const double log_shape_opt = boost::math::tools::brent_find_minima(shape_f, log_shape_lo, log_shape_hi, 40).first;
      const double shape_opt = std::exp(log_shape_opt);
      const double ll_shape = truncated_loglik(s, shape_opt, scale_cur, d_floor, d_ceiling);
      if (std::isfinite(ll_shape) && (!std::isfinite(ll_cur) || ll_shape > ll_cur)) {
        shape_cur = shape_opt;
        ll_cur = ll_shape;
      }

      const auto scale_f = [&](double log_scale) {
        const double ll = truncated_loglik(s, shape_cur, std::exp(log_scale), d_floor, d_ceiling);
        return std::isfinite(ll) ? -ll : pinf();
      };
      const double log_scale_opt = boost::math::tools::brent_find_minima(scale_f, log_scale_lo, log_scale_hi, 40).first;
      const double scale_opt = std::exp(log_scale_opt);
      const double ll_scale = truncated_loglik(s, shape_cur, scale_opt, d_floor, d_ceiling);
      if (std::isfinite(ll_scale) && (!std::isfinite(ll_cur) || ll_scale > ll_cur)) {
        scale_cur = scale_opt;
        ll_cur = ll_scale;
      }

      if (std::isfinite(ll_cur) && std::isfinite(before) && std::abs(ll_cur - before) < 1e-8) break;
    }

    shape = shape_cur;
    scale = scale_cur;
    const double mom_ll = truncated_loglik(s, mom_shape, mom_scale, d_floor, d_ceiling);
    via_ml = std::isfinite(ll_cur) && (!std::isfinite(mom_ll) || ll_cur > mom_ll);
    return true;
  }

  // The floor is a hard lower bound at a very small distance; the ceiling is only
  // known to the precision of the stored samples, so it gets a wider tolerance.
  double floor_tol(double d) { return 1e-12 * std::max(1.0, std::abs(d)); }
  double ceiling_tol(double d) { return 1e-7 * std::max(1.0, std::abs(d)); }

  struct split_t
  {
    vec<double> interior;
    double d_floor = nanx();
    double d_ceiling = pinf();
    double p0 = 0.0;
    double p1 = 0.0;
  };

  bool split_sample(const vec<double>& sample_v, double d_floor, double d_ceiling, size_t min_samples, split_t& split)
  {
    if (sample_v.empty()) return false;

    split.d_floor = std::isfinite(d_floor) ? d_floor : sample_v.front();
    if (std::isfinite(d_ceiling)) {
      if (!(d_ceiling > split.d_floor)) return false;
      split.d_ceiling = d_ceiling;
    } else {
      split.d_ceiling = pinf();
    }

    const size_t n = sample_v.size();
    const size_t nfloor = static_cast<size_t>(
      std::upper_bound(sample_v.begin(), sample_v.end(), split.d_floor + floor_tol(split.d_floor)) - sample_v.begin());
    size_t nceiling = 0;
    if (std::isfinite(split.d_ceiling)) {
      const double cut = split.d_ceiling - ceiling_tol(split.d_ceiling);
      const auto first_ceiling =
        std::lower_bound(sample_v.begin() + static_cast<std::ptrdiff_t>(nfloor), sample_v.end(), cut);
      nceiling = static_cast<size_t>(sample_v.end() - first_ceiling);
    }
    if (nfloor + nceiling > n) return false;

    split.p0 = static_cast<double>(nfloor) / static_cast<double>(n);
    split.p1 = static_cast<double>(nceiling) / static_cast<double>(n);
    if (!(split.p0 + split.p1 < 1.0)) return false;

    const size_t ninterior = n - nfloor - nceiling;
    if (ninterior < min_samples) return false;
    split.interior.assign(sample_v.begin() + static_cast<std::ptrdiff_t>(nfloor),
                          sample_v.begin() + static_cast<std::ptrdiff_t>(nfloor + ninterior));
    return true;
  }

  bool usable(const gamma_cfg_t& cfg)
  {
    return std::isfinite(cfg.shape) && cfg.shape > 0.0 && std::isfinite(cfg.scale) && cfg.scale > 0.0 &&
           std::isfinite(cfg.d_floor) && cfg.d_ceiling > cfg.d_floor && cfg.p0 >= 0.0 && cfg.p1 >= 0.0 &&
           (cfg.p0 + cfg.p1) < 1.0;
  }

  struct trunc_t
  {
    double g_floor = nanx();
    double g_ceiling = nanx();
    double z = nanx();
  };

  bool truncation(const gamma_cfg_t& cfg, trunc_t& tr)
  {
    try {
      const boost::math::gamma_distribution<double> gamma(cfg.shape, cfg.scale);
      tr.g_floor = boost::math::cdf(gamma, cfg.d_floor);
      tr.g_ceiling = std::isfinite(cfg.d_ceiling) ? boost::math::cdf(gamma, cfg.d_ceiling) : 1.0;
      tr.z = tr.g_ceiling - tr.g_floor;
    } catch (const std::exception&) {
      return false;
    }
    return std::isfinite(tr.g_floor) && std::isfinite(tr.g_ceiling) && std::isfinite(tr.z) && tr.z > 0.0;
  }

  double continuous_cdf(const gamma_cfg_t& cfg, const trunc_t& tr, double d)
  {
    try {
      const boost::math::gamma_distribution<double> gamma(cfg.shape, cfg.scale);
      return (boost::math::cdf(gamma, d) - tr.g_floor) / tr.z;
    } catch (const std::exception&) {
      return nanx();
    }
  }
}

bool fit_gamma_mom(const vec<double>& sample_v, gamma_cfg_t& cfg, size_t min_samples)
{
  cfg = {};
  if (sample_v.size() < min_samples) return false;

  double shape = nanx();
  double scale = nanx();
  if (!mom_values(sample_v, shape, scale)) return false;
  cfg.shape = shape;
  cfg.scale = scale;
  return true;
}

bool fit_gamma_ml(const vec<double>& sample_v, gamma_cfg_t& cfg, size_t min_samples, double d_floor, double d_ceiling)
{
  cfg = {};

  split_t split;
  if (!split_sample(sample_v, d_floor, d_ceiling, min_samples, split)) {
    // Keep the boundary counts for callers that report why the fit was rejected.
    if (std::isfinite(split.d_floor)) {
      cfg.p0 = split.p0;
      cfg.p1 = split.p1;
      cfg.d_floor = split.d_floor;
      cfg.d_ceiling = split.d_ceiling;
    }
    return false;
  }

  double shape = nanx();
  double scale = nanx();
  bool via_ml = false;
  if (!truncated_ml_values(split.interior, split.d_floor, split.d_ceiling, shape, scale, via_ml)) return false;

  cfg.shape = shape;
  cfg.scale = scale;
  cfg.p0 = split.p0;
  cfg.p1 = split.p1;
  cfg.d_floor = split.d_floor;
  cfg.d_ceiling = split.d_ceiling;
  cfg.via_ml = via_ml;
  return usable(cfg);
}

double gamma_cdf(const gamma_cfg_t& cfg, double d)
{
  if (!usable(cfg) || !std::isfinite(d)) return nanx();
  if (d < cfg.d_floor - floor_tol(cfg.d_floor)) return 0.0;
  if (d <= cfg.d_floor + floor_tol(cfg.d_floor)) return cfg.p0;
  if (std::isfinite(cfg.d_ceiling) && d >= cfg.d_ceiling - ceiling_tol(cfg.d_ceiling)) return 1.0;

  trunc_t tr;
  if (!truncation(cfg, tr)) return nanx();
  const double t = continuous_cdf(cfg, tr, d);
  if (!std::isfinite(t)) return nanx();
  return std::clamp(cfg.p0 + ((1.0 - cfg.p0 - cfg.p1) * t), 0.0, 1.0);
}

double gamma_tail_low(const gamma_cfg_t& cfg, double d) { return gamma_cdf(cfg, d); }

double gamma_tail_high(const gamma_cfg_t& cfg, double d)
{
  if (!usable(cfg) || !std::isfinite(d)) return nanx();
  if (d <= cfg.d_floor + floor_tol(cfg.d_floor)) return 1.0;
  if (std::isfinite(cfg.d_ceiling) && d >= cfg.d_ceiling - ceiling_tol(cfg.d_ceiling)) return cfg.p1;

  trunc_t tr;
  if (!truncation(cfg, tr)) return nanx();
  const double cdf = continuous_cdf(cfg, tr, d);
  if (!std::isfinite(cdf)) return nanx();
  return std::clamp(cfg.p1 + ((1.0 - cfg.p0 - cfg.p1) * (1.0 - cdf)), 0.0, 1.0);
}

double gamma_pvalue(double d, const gamma_cfg_t& cfg)
{
  if (!is_valid_distance(d) || !usable(cfg)) return nanx();
  const double low = gamma_tail_low(cfg, d);
  const double high = gamma_tail_high(cfg, d);
  if (!std::isfinite(low) || !std::isfinite(high)) return nanx();
  return std::clamp(2.0 * std::min(low, high), 0.0, 1.0);
}

double gamma_quantile(const gamma_cfg_t& cfg, double p)
{
  if (!usable(cfg) || !(p >= 0.0) || !(p <= 1.0)) return nanx();
  if (cfg.p0 > 0.0 && p <= cfg.p0) return cfg.d_floor;
  if (cfg.p1 > 0.0 && p >= 1.0 - cfg.p1) return cfg.d_ceiling;

  const double mass = 1.0 - cfg.p0 - cfg.p1;
  if (!(mass > 0.0)) return nanx();

  trunc_t tr;
  if (!truncation(cfg, tr)) return nanx();
  const double t = std::clamp((p - cfg.p0) / mass, 0.0, 1.0);
  const double gq = std::clamp(tr.g_floor + (t * tr.z), 0.0, 1.0);

  try {
    const boost::math::gamma_distribution<double> gamma(cfg.shape, cfg.scale);
    return boost::math::quantile(gamma, gq);
  } catch (const std::exception&) {
    return nanx();
  }
}
