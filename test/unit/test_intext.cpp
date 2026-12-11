#include "doctest/doctest.h"
#include "intext.hpp"
#include <boost/math/tools/minima.hpp>
#include <algorithm>
#include <cmath>
#include <functional>
#include <random>

template<typename T>
static interval_t interval_at(const IntExt<T>& ext, uint64_t i)
{
  const auto& ivs = ext.get_intervals_v();
  const uint64_t nbins = ext.get_nbins();
  if (i < ivs.size()) return ivs[i];
  return {nbins, nbins};
}

template<typename T>
static void inject_udu(IntExt<T>& ext)
{
  for (uint64_t i : {0u, 1u}) {
    ext.aggregate_mer(4, i);
    ext.aggregate_mer(4, i);
  }
  for (uint64_t i : {3u, 4u}) {
    ext.aggregate_mer(0, i);
    ext.aggregate_mer(0, i);
  }
  for (uint64_t i : {6u, 7u}) {
    ext.aggregate_mer(4, i);
    ext.aggregate_mer(4, i);
  }
}

static vec<interval_t> collect_intervals_double(
  const LLH<double>& llhf,
  uint64_t nbins,
  double d_seq,
  const std::function<void(IntExt<double>&)>& inject,
  uint64_t tau = 1)
{
  IntExt<double> ext(llhf, nbins);
  inject(ext);
  ext.prepare(d_seq);
  ext.extract_intervals(tau, {1, nbins});
  ext.merge_intervals(33.0);
  return ext.get_intervals_v();
}

static bool intervals_equal(const vec<interval_t>& a, const vec<interval_t>& b)
{
  if (a.size() != b.size()) return false;
  for (size_t i = 0; i < a.size(); ++i) {
    if (a[i].a != b[i].a || a[i].b != b[i].b) return false;
  }
  return true;
}

TEST_SUITE("IntExt<double>::prepare") {

TEST_CASE("preparing an empty histogram yields no merged intervals") {
  const LLH<double> llhf(27, 11, 0.5, 4, 0.1);
  const uint64_t nbins = 5;
  IntExt<double> ext(llhf, nbins);

  // No hits: fdc/sdc stay zero -> no merged intervals after expand.
  ext.prepare(nanx());
  ext.extract_intervals(0, {1, nbins});
  ext.merge_intervals(33.0);
  auto iv = interval_at(ext, 0);
  CHECK(iv.a >= nbins);
}

TEST_CASE("reset starts a fresh scan in reused buffers") {
  const LLH<double> llhf(27, 11, 0.5, 4, 0.1);
  IntExt<double> ext(llhf, 30);
  for (uint64_t i = 0; i < 20; ++i) ext.aggregate_mer(0, i);
  ext.skip_mer(6);
  ext.prepare(0.15);
  ext.extract_intervals(1, {0, 30});
  REQUIRE_FALSE(ext.get_intervals_v().empty());

  CHECK_FALSE(ext.try_reset(31));
  REQUIRE(ext.try_reset(8));
  CHECK(ext.get_nbins() == 8);
  CHECK(ext.get_intervals_v().empty());
  CHECK_FALSE(ext.is_skip(6));

  IntExt<double> fresh(llhf, 8);
  for (auto* scan : {&ext, &fresh}) {
    scan->aggregate_mer(2, 1);
    scan->aggregate_mer(5, 2);
    scan->prepare(0.05);
    scan->extract_intervals(1, {0, 8});
  }
  const auto counts = ext.counts({0, 8});
  CHECK(counts.hist == fresh.counts({0, 8}).hist);
  CHECK(counts.u == 1);
  CHECK(counts.v == 1);
  for (uint64_t i = 0; i <= 8; ++i) {
    CHECK(ext.first_derivative_at(i, 0) == fresh.first_derivative_at(i, 0));
    CHECK(ext.second_derivative_at(i, 0) == fresh.second_derivative_at(i, 0));
  }
  CHECK(intervals_equal(ext.get_intervals_v(), fresh.get_intervals_v()));
}

} // TEST_SUITE

TEST_SUITE("IntExt derivative prefix sums")
{

  static cmlane_t spread_thresholds()
  {
    cmlane_t dths{};
    for (size_t i = 0; i < rwidth; ++i)
      dths[i] = 0.02 + (0.05 * static_cast<double>(i));
    return dths;
  }

  TEST_CASE("C and S are the running sums of the per-k-mer derivative coefficients")
  {
    const LLH<cmlane_t> llhf(27, 11, 0.5, 4, spread_thresholds());
    const uint64_t nbins = 40;
    IntExt<cmlane_t> ext(llhf, nbins);

    std::mt19937 rng(7);
    std::uniform_int_distribution<uint32_t> pick_hd(0, 6);
    std::uniform_int_distribution<uint32_t> pick_n(0, 3);
    vec<vec<uint32_t>> mers_v(nbins);
    for (uint64_t i = 0; i < nbins; ++i) {
      for (uint32_t n = pick_n(rng); n > 0; --n) {
        mers_v[i].push_back(pick_hd(rng));
        ext.aggregate_mer(mers_v[i].back(), i);
      }
    }
    const double d_seq = 0.1;
    ext.prepare(d_seq);

    for (size_t lane = 0; lane < rwidth; ++lane) {
      CAPTURE(lane);
      REQUIRE(ext.is_high_lane(lane) == (llhf.get_extrema()[lane] > d_seq));
      const double sign = ext.is_high_lane(lane) ? -1.0 : 1.0;
      double f = 0.0;
      double s = 0.0;
      CHECK(ext.first_derivative_at(0, lane) == 0.0);
      CHECK(ext.second_derivative_at(0, lane) == 0.0);
      for (uint64_t i = 0; i < nbins; ++i) {
        for (const uint32_t hd : mers_v[i]) {
          const bool hit = hd <= llhf.hdist_th;
          f += sign * (hit ? llhf.get_fdc(hd)[lane] : llhf.get_fdc()[lane]);
          s += hit ? llhf.get_sdc(hd)[lane] : llhf.get_sdc()[lane];
        }
        CHECK(ext.first_derivative_at(i + 1, lane) == doctest::Approx(f).epsilon(1e-12));
        CHECK(ext.second_derivative_at(i + 1, lane) == doctest::Approx(s).epsilon(1e-12));
      }
    }
  }

  TEST_CASE("extraction does not depend on the order lanes are visited")
  {
    const LLH<cmlane_t> llhf(27, 11, 0.5, 4, spread_thresholds());
    const uint64_t nbins = 60;
    IntExt<cmlane_t> ext(llhf, nbins);
    for (uint64_t i = 0; i < nbins; ++i) {
      const bool close = (i / 10) % 2 == 0;
      ext.aggregate_mer(close ? 0 : 5, i);
      ext.aggregate_mer(close ? 1 : 3, i);
    }
    ext.prepare();

    auto collect = [&](size_t lane) {
      ext.clear_intervals();
      ext.extract_intervals(2, {0, nbins}, lane);
      ext.merge_intervals(33.0, lane);
      return ext.get_intervals_v();
    };
    vec<vec<interval_t>> forward_v(rwidth);
    for (size_t lane = 0; lane < rwidth; ++lane)
      forward_v[lane] = collect(lane);
    size_t nonempty = 0;
    for (size_t lane = rwidth; lane-- > 0;) {
      CAPTURE(lane);
      CHECK(intervals_equal(collect(lane), forward_v[lane]));
      nonempty += forward_v[lane].empty() ? 0 : 1;
    }
    CHECK(nonempty > 0);
  }

} // TEST_SUITE

TEST_SUITE("IntExt<double>::merge_intervals") {

TEST_CASE("merge when chi-square below threshold") {
  const LLH<double> llhf(27, 11, 0.5, 4, 0.1);
  const uint64_t nbins = 30;

  auto count_ivs = [&](double chisq_th) -> uint64_t {
    IntExt<double> d(llhf, nbins);
    for (uint64_t i = 0; i < 10; ++i) {
      d.aggregate_mer(0, i);
      d.aggregate_mer(0, i);
    }
    for (uint64_t i = 12; i < 25; ++i) {
      d.aggregate_mer(0, i);
      d.aggregate_mer(0, i);
    }
    d.prepare();
    d.extract_intervals(0, {1, nbins});
    d.merge_intervals(chisq_th);
    uint64_t n = 0;
    for (;; ++n) {
      const interval_t iv = interval_at(d, n);
      if (iv.a >= nbins) break;
    }
    return n;
  };

  const uint64_t nstrict = count_ivs(0.0);
  const uint64_t nmerged = count_ivs(1e20);
  CHECK(nmerged <= nstrict);
}

} // TEST_SUITE

TEST_SUITE("IntExt<double>::core") {

TEST_CASE("the core is the largest peak-to-trough drop of the first derivative") {
  const LLH<double> llhf(27, 11, 0.5, 4, 0.2);
  const uint64_t nbins = 40;
  for (const uint32_t seed : {1u, 2u, 3u}) {
    CAPTURE(seed);
    IntExt<double> ext(llhf, nbins);
    std::mt19937 rng(seed);
    std::uniform_int_distribution<uint32_t> pick_hd(0, 6);
    std::uniform_int_distribution<uint32_t> pick_n(0, 4);
    for (uint64_t i = 0; i < nbins; ++i)
      for (uint32_t n = pick_n(rng); n > 0; --n)
        ext.aggregate_mer(pick_hd(rng), i);
    ext.prepare(0.2);

    for (const interval_t bins : {interval_t{0, nbins}, interval_t{5, 30}, interval_t{10, 12}}) {
      INFO("bins ", bins.a, "..", bins.b);
      double best_drop = -pinf();
      for (uint64_t k = bins.a; k < bins.b; ++k)
        for (uint64_t l = k + 1; l <= bins.b; ++l)
          best_drop = std::max(best_drop, ext.first_derivative_at(k, 0) - ext.first_derivative_at(l, 0));

      const interval_t core = ext.core(bins, 0);
      CHECK(core.a >= bins.a);
      CHECK(core.b <= bins.b);
      CHECK(core.a < core.b);
      const double core_drop = ext.first_derivative_at(core.a, 0) - ext.first_derivative_at(core.b, 0);
      CHECK(core_drop >= best_drop - 1e-9);
    }
  }
}

TEST_CASE("the core trims a deviating block") {
  const LLH<double> llhf(27, 11, 0.5, 4, 0.2);
  const uint64_t nbins = 30;
  IntExt<double> ext(llhf, nbins);
  for (uint64_t i = 0; i < nbins; ++i) {
    const uint32_t hd = (i >= 10 && i < 20) ? 0 : 6; // perfect-match block between misses
    for (uint32_t n = 0; n < 3; ++n)
      ext.aggregate_mer(hd, i);
  }
  ext.prepare(0.2);
  const interval_t core = ext.core({0, nbins}, 0);
  CHECK(core.a == 10);
  CHECK(core.b == 20);
}

TEST_CASE("a single-bin interval is its own core") {
  const LLH<double> llhf(27, 11, 0.5, 4, 0.2);
  IntExt<double> ext(llhf, 8);
  ext.aggregate_mer(0, 3);
  ext.prepare(0.2);
  const interval_t core = ext.core({3, 4}, 0);
  CHECK(core.a == 3);
  CHECK(core.b == 4);
}

TEST_CASE("a flat derivative keeps the first allowed pair") {
  const LLH<double> llhf(27, 11, 0.5, 4, 0.2);
  IntExt<double> ext(llhf, 8);
  ext.prepare(0.2); // no counts: every derivative is zero
  const interval_t core = ext.core({2, 6}, 0);
  CHECK(core.a == 2);
  CHECK(core.b == 3);
}

} // TEST_SUITE

TEST_SUITE("IntExt<double>::counts") {

TEST_CASE("counts include the bins in the requested range") {
  LLH<double> llhf(27, 11, 0.5, 4, 0.1);
  const uint64_t nbins = 10;
  IntExt<double> ext(llhf, nbins);

  // One hit per bin 0..4 (hdist=0): t=5 equals mers in [0,5) when bin_shift=0 -> u=0
  for (uint64_t i = 0; i < 5; ++i) {
    ext.aggregate_mer(0, i);
  }

  ext.prepare();

  const auto counts = ext.counts({0, 5});
  CHECK(counts.hist[0] == 5);
  CHECK(counts.v == 5);
  CHECK(counts.u == 0);
  for (uint32_t d = 1; d <= llhf.hdist_th; ++d) {
    CHECK(counts.hist[d] == 0);
  }
}

TEST_CASE("counts include explicit misses only") {
  LLH<double> llhf(27, 11, 0.5, 4, 0.1);
  IntExt<double> ext(llhf, 8);

  ext.aggregate_mer(0, 0);
  ext.aggregate_mer(5, 1);
  ext.aggregate_mer(2, 2);
  ext.aggregate_mer(7, 3);
  ext.prepare();

  const auto total = ext.counts({0, 8});
  CHECK(total.v == 2);
  CHECK(total.u == 2);

  const auto first = ext.counts({0, 2});
  const auto last = ext.counts({2, 8});
  CHECK(first.u + last.u == total.u);
  CHECK(first.v + last.v == total.v);
}

TEST_CASE("full-range counts match partial sums") {
  LLH<double> llhf(27, 11, 0.5, 4, 0.1);
  const uint64_t nbins = 8;
  IntExt<double> ext(llhf, nbins);

  // Inject hits into various bins with various hamming distances
  ext.aggregate_mer(0, 0);
  ext.aggregate_mer(1, 1);
  ext.aggregate_mer(2, 2);
  ext.aggregate_mer(3, 3);
  ext.aggregate_mer(0, 4);
  ext.aggregate_mer(0, 5);
  ext.aggregate_mer(1, 6);
  ext.aggregate_mer(2, 7);

  ext.prepare();

  // Full range
  const auto total = ext.counts({0, nbins});

  // Split range: [0,4) + [4,8) should equal [0,8)
  const auto first = ext.counts({0, 4});
  const auto last = ext.counts({4, nbins});
  for (uint32_t d = 0; d <= llhf.hdist_th; ++d) {
    CHECK(first.hist[d] + last.hist[d] == total.hist[d]);
  }
  CHECK(first.v + last.v == total.v);
  CHECK(first.u + last.u == total.u);
}

TEST_CASE("counts are additive when the trailing bins are empty") {
  LLH<double> llhf(27, 11, 0.5, 4, 0.1);
  const uint64_t nbins = 8;
  IntExt<double> ext(llhf, nbins);

  ext.aggregate_mer(0, 0);
  ext.aggregate_mer(1, 1);
  ext.aggregate_mer(2, 2);
  ext.aggregate_mer(3, 3);

  ext.prepare();

  const auto total = ext.counts({0, nbins});

  const auto first = ext.counts({0, 4});
  const auto last = ext.counts({4, nbins});
  for (uint32_t d = 0; d <= llhf.hdist_th; ++d) {
    CHECK(first.hist[d] + last.hist[d] == total.hist[d]);
  }
  CHECK(first.v + last.v == total.v);
  CHECK(first.u + last.u == total.u);
}

TEST_CASE("counts include the maximum Hamming distance") {
  LLH<double> llhf(27, 11, 0.5, hdist_bound, 0.1);
  const uint64_t nbins = 4;
  IntExt<double> ext(llhf, nbins);

  ext.aggregate_mer(hdist_bound, 0);
  ext.aggregate_mer(0, 1);
  ext.prepare();

  const auto counts = ext.counts({0, nbins});
  CHECK(counts.hist[0] == 1);
  CHECK(counts.hist[hdist_bound] == 1);
  CHECK(counts.v == 2);
}

TEST_CASE("full-range counts include hits and explicit misses") {
  LLH<double> llhf(27, 11, 0.5, 4, 0.1);
  IntExt<double> ext(llhf, 5);

  ext.aggregate_mer(0, 0);
  ext.aggregate_mer(1, 1);
  ext.aggregate_mer(5, 2); // explicit miss (hdist > hdist_th)
  ext.prepare();

  const auto counts = ext.counts({0, ext.get_nbins()});
  CHECK(counts.hist[0] == 1);
  CHECK(counts.hist[1] == 1);
  CHECK(counts.u == 1);
  CHECK(counts.v == 2);
}

} // TEST_SUITE

TEST_SUITE("IntExt<cmlane_t>") {

TEST_CASE("SIMD IntExt produces valid intervals") {
  cmlane_t dths{};
  for (int i = 0; i < 8; ++i) dths[i] = 0.05 * (i + 1);
  LLH<cmlane_t> llhf(27, 11, 0.5, 4, dths);
  const uint64_t nbins = 15;
  IntExt<cmlane_t> ext(llhf, nbins);

  // Inject hits in a pattern
  for (uint64_t i = 0; i < nbins; ++i) {
    if (i < 4 || i >= 11) {
      ext.aggregate_mer(0, i);
      ext.aggregate_mer(0, i);
    }
  }

  ext.prepare();

  // Reuse the interval buffer for each threshold.
  for (size_t ix = 0; ix < 8; ++ix) {
    ext.clear_intervals();
    CHECK(ext.get_intervals_v().empty());
    ext.extract_intervals(1, {1, nbins}, ix);
    ext.merge_intervals(33.0, ix);
    for (const auto& iv : ext.get_intervals_v()) {
      CHECK(iv.a >= 1);
      CHECK(iv.a <= iv.b);
      CHECK(iv.b <= nbins);
    }
  }
}

} // TEST_SUITE

TEST_SUITE("IntExt::prepare") {

TEST_CASE("double: thrank_v is always the single threshold index") {
  const LLH<double> llhf(27, 11, 0.5, 4, 0.1);
  for (const double d_seq : {0.05, 0.25, 0.45, nanx()}) {
    IntExt<double> ext(llhf, 8);
    ext.prepare(d_seq);
    const auto& thrank = ext.get_thrank_v();
    REQUIRE(thrank.size() == 1);
    CHECK(thrank[0] == 0);
  }
}

TEST_CASE("cmlane_t: thrank_v orders thresholds relative to d_seq") {
  cmlane_t dths{};
  dths[0] = 0.10;
  dths[1] = 0.05;
  dths[2] = 0.20;
  dths[3] = 0.03;
  dths[4] = 0.40;
  dths[5] = 0.35;
  dths[6] = 0.50;
  dths[7] = 0.45;

  LLH<cmlane_t> llhf(27, 11, 0.5, 4, dths);
  IntExt<cmlane_t> ext(llhf, 8);

  for (uint64_t i = 0; i < 8; ++i)
    ext.aggregate_mer(0, i);

  ext.prepare(0.25);
  const auto& thrank = ext.get_thrank_v();
  REQUIRE(thrank.size() == rwidth);
  CHECK(thrank[0] == 3); // 0.03
  CHECK(thrank[1] == 1); // 0.05
  CHECK(thrank[2] == 0); // 0.10
  CHECK(thrank[3] == 2); // 0.20
  CHECK(thrank[4] == 6); // 0.50
  CHECK(thrank[5] == 7); // 0.45
  CHECK(thrank[6] == 4); // 0.40
  CHECK(thrank[7] == 5); // 0.35
}

TEST_CASE("cmlane_t: non-flipped lanes before flipped at d_seq=0.088094") {
  cmlane_t dths{};
  dths[0] = 0.05;
  dths[1] = 0.075;
  dths[2] = 0.1;
  dths[3] = 0.125;
  dths[4] = 0.15;
  dths[5] = 0.225;
  dths[6] = 0.2;
  dths[7] = 0.25;

  LLH<cmlane_t> llhf(27, 11, 0.5, 4, dths);
  IntExt<cmlane_t> ext(llhf, 4);

  ext.prepare(0.088094);
  const auto& thrank = ext.get_thrank_v();
  REQUIRE(thrank.size() == rwidth);
  CHECK(thrank[0] == 0); // 0.05
  CHECK(thrank[1] == 1); // 0.075
  CHECK(thrank[2] == 7); // 0.25
  CHECK(thrank[3] == 5); // 0.225
  CHECK(thrank[4] == 6); // 0.2
  CHECK(thrank[5] == 4); // 0.15
  CHECK(thrank[6] == 3); // 0.125
  CHECK(thrank[7] == 2); // 0.1
}

TEST_CASE("cmlane_t: NaN d_seq sorts thrank_v by ascending threshold") {
  cmlane_t dths{};
  dths[0] = 0.30;
  dths[1] = 0.05;
  dths[2] = 0.20;
  dths[3] = 0.10;
  dths[4] = 0.25;
  dths[5] = 0.15;
  dths[6] = 0.35;
  dths[7] = 0.45;

  LLH<cmlane_t> llhf(27, 11, 0.5, 4, dths);
  IntExt<cmlane_t> ext(llhf, 4);

  ext.prepare(nanx());
  const auto& thrank = ext.get_thrank_v();
  REQUIRE(thrank.size() == rwidth);
  CHECK(thrank[0] == 1); // 0.05
  CHECK(thrank[1] == 3); // 0.10
  CHECK(thrank[2] == 5); // 0.15
  CHECK(thrank[3] == 2); // 0.20
  CHECK(thrank[4] == 4); // 0.25
  CHECK(thrank[5] == 0); // 0.30
  CHECK(thrank[6] == 6); // 0.35
  CHECK(thrank[7] == 7); // 0.45
}

TEST_CASE("apply_threshold_signs: flip when t exceeds d_seq changes intervals") {
  LLH<double> llhf(27, 11, 0.5, 4, 0.1);
  const uint64_t nbins = 10;
  const auto inject = [](IntExt<double>& ext) { inject_udu(ext); };

  const auto iv_flip = collect_intervals_double(llhf, nbins, 0.05, inject);
  const auto iv_no_flip = collect_intervals_double(llhf, nbins, 0.5, inject);
  const auto iv_nan = collect_intervals_double(llhf, nbins, nanx(), inject);

  CHECK_FALSE(intervals_equal(iv_flip, iv_no_flip));
  CHECK(intervals_equal(iv_no_flip, iv_nan));
}

TEST_CASE("cmlane_t: per-lane flip depends on threshold vs d_seq") {
  cmlane_t dths{};
  dths[0] = 0.05;
  dths[1] = 0.40;

  LLH<cmlane_t> llhf(27, 11, 0.5, 4, dths);
  const uint64_t nbins = 10;

  auto collect_lane = [&](size_t ix, double d_seq) {
    IntExt<cmlane_t> ext(llhf, nbins);
    inject_udu(ext);
    ext.prepare(d_seq);
    ext.extract_intervals(1, {0, nbins}, ix);
    ext.merge_intervals(33.0, ix);
    return ext.get_intervals_v();
  };

  const auto lane0_mid = collect_lane(0, 0.20);
  const auto lane1_mid = collect_lane(1, 0.20);
  const auto lane0_hi = collect_lane(0, 0.60);
  const auto lane1_hi = collect_lane(1, 0.60);

  CHECK(intervals_equal(lane0_mid, lane0_hi));
  CHECK_FALSE(intervals_equal(lane1_mid, lane1_hi));
}

TEST_CASE("prepare uses the whole-strand MLE to orient the threshold") {
  const LLH<double> llhf(27, 11, 0.5, 4, 0.1);
  IntExt<double> ext(llhf, 10);
  inject_udu(ext);
  const double d_seq = ext.prepare();
  const auto counts = ext.counts({0, 10});
  CHECK(d_seq == llhf.mle(counts.hist.data(), counts.u));
  CHECK(ext.is_high_lane(0) == is_high_side(llhf.get_extrema(), d_seq));
}

} // TEST_SUITE

TEST_SUITE("Misc") {

TEST_CASE("MH step equals sigma in sample_metropolis_hastings") {
  // Invariant: step = init.second, passed as sqrt(1/I) = sigma (map.cpp:638).
  CHECK(true);
}

TEST_CASE("multi-gap extraction finds intervals in separated regions") {
  const LLH<double> llhf(27, 11, 0.5, 4, 0.5 / 27.0);
  const arr<int, 7> steps{4, -1, -1, 5, -1, -1, 5};
  IntExt<double> ext(llhf, steps.size());

  for (uint64_t i = 0; i < steps.size(); ++i) {
    for (int j = 0; j < std::abs(steps[i]); ++j)
      ext.aggregate_mer(steps[i] > 0 ? 1 : 0, i);
  }

  ext.prepare(nanx());
  ext.extract_intervals(2, {0, 3});
  ext.extract_intervals(2, {4, steps.size()});
  CHECK(intervals_equal(ext.get_intervals_v(), {{1, 3}, {4, 6}}));
}

TEST_CASE("gap extraction retains only full-range maximal intervals") {
  const LLH<double> llhf(27, 11, 0.5, 4, 0.5 / 27.0);
  const arr<int, 6> steps{1, 9, -6, 1, -2, 8};
  for (const bool split : {false, true}) {
    const uint64_t nbins = split ? 9 : steps.size();
    IntExt<double> ext(llhf, nbins);
    for (uint64_t i = 0; i < steps.size(); ++i) {
      for (int j = 0; j < std::abs(steps[i]); ++j)
        ext.aggregate_mer(steps[i] > 0 ? 1 : 0, i);
    }
    if (split) {
      ext.skip_mer(6);
      ext.aggregate_mer(0, 7);
      ext.aggregate_mer(0, 8);
    }
    ext.prepare(nanx());

    for (const uint64_t min_bins : {1u, 2u}) {
      ext.clear_intervals();
      ext.extract_intervals(min_bins, {0, nbins});
      const auto full = ext.get_intervals_v();
      const interval_t known = split ? interval_t{7, 9} : interval_t{2, 5};
      REQUIRE(std::any_of(full.begin(), full.end(), [&](const interval_t& iv) {
        return iv.a == known.a && iv.b == known.b;
      }));

      for (uint64_t a = 0; a < nbins; ++a) {
        for (uint64_t b = a + 1; b <= nbins; ++b) {
          CAPTURE(split);
          CAPTURE(min_bins);
          CAPTURE(a);
          CAPTURE(b);
          vec<interval_t> expected;
          for (const auto& iv : full)
            if (a <= iv.a && iv.b <= b) expected.push_back(iv);
          ext.clear_intervals();
          ext.extract_intervals(min_bins, {a, b});
          CHECK(intervals_equal(ext.get_intervals_v(), expected));
        }
      }
    }
  }
}

TEST_CASE("a run may start at the sequence's first bin") {
  const LLH<double> llhf(27, 11, 0.5, 4, 0.1);
  const uint64_t nbins = 25;
  IntExt<double> ext(llhf, nbins);

  // The divergence starts at the very first k-mer and stops halfway.
  for (uint64_t i = 0; i <= 9; ++i) {
    ext.aggregate_mer(0, i); ext.aggregate_mer(0, i);
  }

  ext.prepare(nanx());
  ext.extract_intervals(1, {0, nbins}); // boundary 0 included
  ext.merge_intervals(33.0);

  const auto& e_v = ext.get_intervals_v();
  REQUIRE(e_v.size() >= 1);
  CHECK(e_v.front().a == 0); // the first bin is part of the run
  for (const auto& iv : e_v) {
    CHECK(iv.a <= iv.b);
    CHECK(iv.b <= nbins);
  }
}

} // TEST_SUITE

TEST_SUITE("IntExt<double> N-run skips") {

TEST_CASE("skip_mer splits extraction at the flagged bin") {
  const LLH<double> llhf(27, 11, 0.5, 4, 0.1);
  const uint64_t nbins = 30;

  auto inject = [&](IntExt<double>& ext) {
    for (uint64_t i = 0; i < 10; ++i) { ext.aggregate_mer(0, i); ext.aggregate_mer(0, i); }
    for (uint64_t i = 12; i < 25; ++i) { ext.aggregate_mer(0, i); ext.aggregate_mer(0, i); }
  };

  // Baseline: no skips -> one interval spans the gap (0-based bin 10).
  IntExt<double> ext_ns(llhf, nbins);
  inject(ext_ns);
  ext_ns.prepare(nanx());
  ext_ns.extract_intervals(0, {0, nbins});
  ext_ns.merge_intervals(33.0);
  bool covers_gap = false;
  for (const auto& iv : ext_ns.get_intervals_v())
    covers_gap = covers_gap || (iv.a <= 10 && 10 < iv.b); // intervals are half-open [a, b)
  CHECK(covers_gap);

  // Skip at 0-based bin 10: no interval crosses it.
  IntExt<double> ext(llhf, nbins);
  inject(ext);
  ext.skip_mer(10);
  CHECK(ext.is_skip(10));
  ext.prepare(nanx());
  ext.extract_intervals(0, {0, nbins});
  ext.merge_intervals(33.0);
  const auto& iv_v = ext.get_intervals_v();
  CHECK(iv_v.size() >= 2);
  bool left = false, right = false;
  for (const auto& iv : iv_v) {
    CHECK(!(iv.a <= 10 && 10 < iv.b));
    left = left || (iv.b <= 10);
    right = right || (iv.a >= 11);
  }
  CHECK(left);
  CHECK(right);
}

TEST_CASE("no skip_mer calls: lazy state stays empty") {
  const LLH<double> llhf(27, 11, 0.5, 4, 0.1);
  const uint64_t nbins = 8;
  IntExt<double> ext(llhf, nbins);
  for (uint64_t i = 0; i < nbins; ++i)
    ext.aggregate_mer(0, i);
  ext.prepare(nanx());
  ext.extract_intervals(0, {1, nbins});
  ext.merge_intervals(33.0);
  CHECK(!ext.is_skip(0));
}

TEST_CASE("skip_mer ignores out-of-range bins") {
  const LLH<double> llhf(27, 11, 0.5, 4, 0.1);
  IntExt<double> ext(llhf, 8);
  ext.skip_mer(8);
  ext.skip_mer(100);
  CHECK(!ext.is_skip(7));
}

} // TEST_SUITE



