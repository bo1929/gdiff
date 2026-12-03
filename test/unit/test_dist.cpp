#include "doctest/doctest.h"
#include "bgamma.hpp"
#include "dist.hpp"
#include "map.hpp"
#include <algorithm>
#include <boost/math/distributions/gamma.hpp>
#include <cmath>
#include <random>

TEST_SUITE("gamma significance") {

TEST_CASE("gamma_pvalue reads the p-value off the fitted gamma") {
  gamma_cfg_t cfg;
  cfg.shape = 4.0;
  cfg.scale = 0.02;
  cfg.d_floor = 0.0;
  cfg.d_ceiling = pinf();
  const boost::math::gamma_distribution<double> gamma(cfg.shape, cfg.scale);

  const double median = boost::math::median(gamma);
  CHECK(gamma_pvalue(median, cfg) == doctest::Approx(1.0)); // the median sits in both tails

  // Both tails land on the same scale: an unusually similar record and an unusually divergent
  // one are scored alike.
  const double low = boost::math::quantile(gamma, 1e-4);
  const double high = boost::math::quantile(gamma, 1.0 - 1e-4);
  CHECK(gamma_pvalue(low, cfg) == doctest::Approx(2e-4).epsilon(0.02));
  CHECK(gamma_pvalue(high, cfg) == doctest::Approx(2e-4).epsilon(0.02));

  // No usable fit, or no distance: the row stays untested.
  const gamma_cfg_t no_cfg;
  CHECK(std::isnan(gamma_pvalue(0.1, no_cfg)));
  CHECK(std::isnan(gamma_pvalue(nanx(), cfg)));
}

} // TEST_SUITE

TEST_SUITE("make_window_plan") {

TEST_CASE("window span rounds up to whole bins") {
  CHECK(tau_in_bins(500, 0) == 500);
  CHECK(tau_in_bins(1, 0) == 1);
  CHECK(tau_in_bins(10, 1) == 10);
  CHECK(tau_in_bins(9, 1) == 10); // ceil(9 / 2) * 2
  CHECK(tau_in_bins(5, 2) == 8);  // ceil(5 / 4) * 4
  CHECK(tau_in_bins(0, 2) == 4);  // never shorter than one bin
  CHECK(tau_in_bins(50, 2) == 52); // the bin_shift=2 case below, directly
}

TEST_CASE("one global sample is split across sources, skipping short ones") {
  constexpr uint64_t k = 5;
  constexpr uint64_t tau = 10;
  const vec<uint64_t> source_lens_v{100, 10, 200}; // 10 bases cannot hold k + tau - 1 = 14
  std::mt19937 rng(7);

  const window_plan_t wp = make_window_plan(source_lens_v, k, tau, 0, 20, rng);

  CHECK(wp.nwinmers == tau);
  CHECK(wp.nwins() == 20);
  REQUIRE(wp.sources_v.size() == 2);
  CHECK(wp.sources_v[0].bix == 0);
  CHECK(wp.sources_v[1].bix == 2);
  CHECK(wp.sources_v[0].enmers == 100 - k + 1);
  CHECK(wp.sources_v[1].enmers == 200 - k + 1);

  vec<uint64_t> all_v;
  for (const window_plan_t::source_t& src : wp.sources_v) {
    CHECK(std::is_sorted(src.starts_v.begin(), src.starts_v.end()));
    for (const uint64_t start : src.starts_v) {
      CHECK(start + wp.nwinmers <= src.enmers);
      all_v.push_back(start);
    }
  }
  std::sort(all_v.begin(), all_v.end());
  CHECK(std::adjacent_find(all_v.begin(), all_v.end()) == all_v.end()); // no window drawn twice
}

TEST_CASE("bin_shift quantises the draw to whole bins") {
  constexpr uint64_t k = 5;
  constexpr uint64_t tau = 9;
  std::mt19937 rng(5);
  // bin_size 2 rounds tau=9 up to a 10-mer window, so 44 whole-bin positions fit in 96.
  const window_plan_t wp = make_window_plan(vec<uint64_t>{100}, k, tau, 1, 20, rng);

  CHECK(wp.nwinmers == 10);
  REQUIRE(wp.sources_v.size() == 1);
  CHECK(wp.nwins() == 20);
  for (const uint64_t start : wp.sources_v[0].starts_v)
    CHECK(start <= 43);
}

TEST_CASE("sources without room yield an empty plan") {
  std::mt19937 rng(3);
  const window_plan_t wp = make_window_plan(vec<uint64_t>{4, 13}, 5, 10, 0, 20, rng);
  CHECK(wp.nwinmers == 10);
  CHECK(wp.nwins() == 0);
  CHECK(wp.sources_v.empty());
}

} // TEST_SUITE

TEST_SUITE("dist helpers") {

TEST_CASE("select_strand_distance prefers finite lower distance") {
  {
    const auto [d, s] = select_strand_distance(0.1, 0.2);
    CHECK(d == doctest::Approx(0.1));
    CHECK(s == '+');
  }
  {
    const auto [d, s] = select_strand_distance(0.3, 0.1);
    CHECK(d == doctest::Approx(0.1));
    CHECK(s == '-');
  }
  {
    const auto [d, s] = select_strand_distance(0.2, 0.2);
    CHECK(d == doctest::Approx(0.2));
    CHECK(s == '+');
  }
  {
    const auto [d, s] = select_strand_distance(nanx(), 0.2);
    CHECK(d == doctest::Approx(0.2));
    CHECK(s == '-');
  }
  {
    const auto [d, s] = select_strand_distance(0.2, nanx());
    CHECK(d == doctest::Approx(0.2));
    CHECK(s == '+');
  }
  {
    const auto [d, s] = select_strand_distance(nanx(), nanx());
    CHECK(std::isnan(d));
    CHECK(s == '.');
  }
}

TEST_CASE("linear_quantile on sorted values") {
  CHECK(std::isnan(linear_quantile({}, 0.5)));
  CHECK(linear_quantile({0.4}, 0.5) == doctest::Approx(0.4));
  const vec<double> v{0.0, 0.5, 1.0};
  CHECK(linear_quantile(v, 0.0) == doctest::Approx(0.0));
  CHECK(linear_quantile(v, 1.0) == doctest::Approx(1.0));
  CHECK(linear_quantile(v, 0.5) == doctest::Approx(0.5));
  CHECK(linear_quantile({0.0, 10.0}, 0.25) == doctest::Approx(2.5));
}

TEST_CASE("validate_binning rejects oversized bins") {
  CHECK(validate_binning(0, 10));
  CHECK(validate_binning(3, 8));
  CHECK_FALSE(validate_binning(4, 8)); // bin_size=16 > tau
  CHECK_FALSE(validate_binning(17, 100));
}

} // TEST_SUITE

TEST_SUITE("gamma background thresholds") {

TEST_CASE("method of moments recovers a known gamma") {
  const double shape = 4.0;
  const double scale = 0.02;
  const boost::math::gamma_distribution<double> gamma(shape, scale);
  const size_t n = 20000;
  vec<double> sample;
  sample.reserve(n);
  for (size_t i = 0; i < n; ++i)
    sample.push_back(boost::math::quantile(gamma, (static_cast<double>(i) + 0.5) / static_cast<double>(n)));

  gamma_cfg_t cfg;
  REQUIRE(fit_gamma_mom(sample, cfg, 8));
  CHECK(cfg.shape == doctest::Approx(shape).epsilon(0.02));
  CHECK(cfg.scale == doctest::Approx(scale).epsilon(0.02));
}

TEST_CASE("a short sample fails") {
  const vec<double> sample{0.1, 0.2, 0.3};
  gamma_cfg_t cfg;
  CHECK_FALSE(fit_gamma_ml(sample, cfg, 8));

  // The caller's minimum - a tenth of the pool - gates the gamma fit as well: twelve values
  // fit when ten are asked for, and do not when more are.
  vec<double> twelve;
  for (int i = 0; i < 12; ++i)
    twelve.push_back(0.02 + 0.02 * static_cast<double>(i));
  CHECK(fit_gamma_ml(twelve, cfg, 10));
  CHECK(std::isfinite(cfg.shape));
  CHECK_FALSE(fit_gamma_ml(twelve, cfg, 20));
}

TEST_CASE("the fit carries the floor spike separately and keeps the gamma on the rest") {
  // A pool with a fifth of its windows pinned at the estimable floor: windows with the same
  // histogram get the same MLE, so that is an exact point mass, and a gamma fitted straight to the
  // pool collapses onto it (shape 1.18 here instead of 2). The hurdle counts the spike and fits the
  // windows above it, which recovers both the share and the shape.
  const double shape = 2.0;
  const double scale = 0.165;
  const double floor_d = 2e-7;
  const boost::math::gamma_distribution<double> gamma(shape, scale);
  const size_t n = 500;
  const size_t nfloor = n / 5;

  vec<double> pool(nfloor, floor_d);
  for (size_t i = 0; i < n - nfloor; ++i)
    pool.push_back(boost::math::quantile(gamma, (static_cast<double>(i) + 0.5) / static_cast<double>(n - nfloor)));
  std::sort(pool.begin(), pool.end());

  gamma_cfg_t bare_cfg;
  REQUIRE(fit_gamma_mom(pool, bare_cfg, 8));
  CHECK(bare_cfg.shape < 1.5); // the spike drags the moment fit down

  gamma_cfg_t cfg;
  REQUIRE(fit_gamma_ml(pool, cfg, 8));
  CHECK(cfg.p0 == doctest::Approx(0.2).epsilon(0.02));
  CHECK(cfg.d_floor == doctest::Approx(floor_d));
  CHECK(cfg.shape == doctest::Approx(shape).epsilon(0.05));
  CHECK(cfg.via_ml);

  // The hurdle is a distribution over the whole domain, so it also scores records: one at the floor
  // sits in the spike's mass.
  CHECK(gamma_pvalue(floor_d, cfg) == doctest::Approx(2.0 * cfg.p0).epsilon(0.02));
}

TEST_CASE("the hurdle anchors at the physical floor when the sample minimum is above it")
{
  const double floor_d = 2e-7;
  vec<double> sample;
  for (int i = 0; i < 500; ++i)
    sample.push_back(floor_d + 0.001 + 0.0001 * static_cast<double>(i));
  gamma_cfg_t cfg;
  REQUIRE(fit_gamma_ml(sample, cfg, 10, floor_d));
  CHECK(cfg.d_floor == doctest::Approx(floor_d));
  CHECK(cfg.p0 == doctest::Approx(0.0));
  CHECK(cfg.shape > 0.0);

  const auto result = level_thresholds(sample, {0.1}, 10, floor_d);
  REQUIRE(result.skip.empty());
  REQUIRE(!result.thresholds_v.empty());
  CHECK(result.thresholds_v.front().distance > floor_d);
}

TEST_CASE("map skips gamma thresholds outside the distance model domain")
{
  vec<double> pool;
  for (size_t i = 0; i < 1000; ++i)
    pool.push_back(0.01 + 0.0008 * static_cast<double>(i));

  const vec<double> levels{0.01, 0.001, 0.0001};
  const auto result = level_thresholds(pool, levels, 10, 1e-9);
  REQUIRE(result.skip.empty());
  const boost::math::gamma_distribution<double> model(result.gamma_cfg.shape, result.gamma_cfg.scale);
  REQUIRE(boost::math::quantile(model, 1.0 - levels.back()) > UB);
  REQUIRE(!result.thresholds_v.empty());
  for (const auto& threshold : result.thresholds_v) {
    CHECK(is_valid_distance(threshold.distance));
    // Only the lower tails lie inside the model domain for this pool.
    CHECK(threshold.distance == doctest::Approx(boost::math::quantile(model, threshold.pi)));
  }
}

TEST_CASE("a level inside the floor mass loses only its lower threshold, and the report says so")
{
  // A fifth of the pool sits at the floor, so p0 = 0.2: pi = 0.1 asks for a lower quantile inside the
  // spike, pi = 0.3 does not.
  const double floor_d = 2e-7;
  const boost::math::gamma_distribution<double> gamma(2.0, 0.05);
  const size_t n = 500;
  vec<double> pool(n / 5, floor_d);
  for (size_t i = 0; i < n - (n / 5); ++i)
    pool.push_back(boost::math::quantile(gamma, (static_cast<double>(i) + 0.5) / static_cast<double>(n - (n / 5))));

  const auto result = level_thresholds(pool, {0.1, 0.3}, 10, floor_d);
  REQUIRE(result.skip.empty());
  REQUIRE(result.drops_v.size() == 1);
  CHECK(result.drops_v[0].low);
  CHECK(result.drops_v[0].pi == doctest::Approx(0.1));
  CHECK(result.drops_v[0].reason.find("floor mass") != std::string::npos);
  // Both upper thresholds and the 0.3 lower one are placed.
  const auto& thresholds = result.thresholds_v;
  REQUIRE(thresholds.size() == 3);
  CHECK(thresholds.front().pi == doctest::Approx(0.3));
  CHECK(thresholds[0].distance < thresholds[1].distance);
  CHECK(thresholds[1].distance < thresholds[2].distance);
}

TEST_CASE("a level is the tail probability on each side, undivided")
{
  const boost::math::gamma_distribution<double> gamma(3.0, 0.02);
  vec<double> pool;
  for (size_t i = 0; i < 1000; ++i)
    pool.push_back(boost::math::quantile(gamma, (static_cast<double>(i) + 0.5) / 1000.0));
  const auto result = level_thresholds(pool, {0.05}, 10, 1e-9);
  REQUIRE(result.skip.empty());
  const auto& thresholds = result.thresholds_v;
  REQUIRE(thresholds.size() == 2);
  const boost::math::gamma_distribution<double> model(result.gamma_cfg.shape, result.gamma_cfg.scale);
  CHECK(thresholds[0].distance == doctest::Approx(boost::math::quantile(model, 0.05)));
  CHECK(thresholds[1].distance == doctest::Approx(boost::math::quantile(model, 0.95)));
  CHECK(thresholds[0].pi == doctest::Approx(0.05));
  CHECK(thresholds[1].pi == doctest::Approx(0.05));
}

TEST_CASE("a rejected fit says why it was rejected")
{
  const auto too_few = level_thresholds(vec<double>(5, 0.1), {0.1}, 10);
  CHECK(too_few.thresholds_v.empty());
  CHECK(too_few.skip.find("at least 10") != std::string::npos);

  vec<double> spike(100, 1e-9);
  for (int i = 0; i < 5; ++i)
    spike.push_back(0.01 + 0.01 * static_cast<double>(i));
  const auto too_few_above_floor = level_thresholds(spike, {0.1}, 20, 1e-9);
  CHECK(too_few_above_floor.thresholds_v.empty());
  CHECK(too_few_above_floor.skip.find("5 interior windows") != std::string::npos);
}

} // TEST_SUITE

TEST_SUITE("hdist threshold")
{
  TEST_CASE("the >20 Mbp cap applies only to an unset --hdist-th")
  {
    const uint64_t small = 19ull * 1000 * 1000;
    const uint64_t large = 20ull * 1000 * 1000;

    // Unset: a large input is capped to 2, a small one keeps the default.
    CHECK(hdist_th_for(large, std::nullopt) == 2);
    CHECK(hdist_th_for(small, std::nullopt) == 3);

    // Explicit: the requested value is honoured whatever the length.
    CHECK(hdist_th_for(large, 3) == 3);
    CHECK(hdist_th_for(large, 5) == 5);

    // An explicit request at or below the cap is unchanged.
    CHECK(hdist_th_for(large, 2) == 2);
    CHECK(hdist_th_for(large, 1) == 1);
  }
}
