#ifndef _RECORDS_HPP
#define _RECORDS_HPP

// The per-interval output record and the helpers that turn bin ranges into reported coordinates
// and adjust the interval p-values.

#include "distance.hpp"
#include "types.hpp"
#include <algorithm>
#include <cassert>
#include <cmath>
#include <cstddef>
#include <cstdint>

struct record_t
{
  size_t bix;        // batch index of the source query
  interval_t seq_iv; // 1-based inclusive coordinates on query
  size_t th_ix;      // Index of the threshold lane that claimed the interval
  bool is_rc;
  char strand;                // Strand symbol relative to the closer strand of the query
  double d;                   // Interval MLE, NaN without hits
  double d_seq;               // Whole-query MLE on this strand
  double p_interval = nanx(); // chi-square p-value of the interval vs the sampled null center
  double q_interval = nanx(); // BH-adjusted p_interval, per strand
  double p_gamma = nanx();    // two-sided p-value from the fitted hurdle gamma
};

// Convert zero-based half-open bins to one-based inclusive base coordinates.
inline interval_t bins_to_sequence_coordinates(interval_t bins, uint64_t bin_shift, uint64_t enmers, uint32_t k)
{
  assert(bins.a < bins.b);
  const uint64_t a = (bins.a << bin_shift) + 1;
  const uint64_t b = std::min(bins.b << bin_shift, enmers) + k - 1;
  return {a, b};
}

// Per-strand Benjamini-Hochberg adjustment of the interval-level p-values.
inline void benjamini_hochberg_intervals(vec<record_t>& records_v)
{
  for (bool is_rc : {false, true}) {
    vec<size_t> idx_v;
    for (size_t i = 0; i < records_v.size(); ++i)
      if (records_v[i].is_rc == is_rc && std::isfinite(records_v[i].p_interval)) idx_v.push_back(i);
    if (idx_v.empty()) continue;

    std::sort(
      idx_v.begin(), idx_v.end(), [&](size_t a, size_t b) { return records_v[a].p_interval < records_v[b].p_interval; });

    const double m = static_cast<double>(idx_v.size());
    double q_min = 1.0;
    for (size_t i = idx_v.size(); i-- > 0;) {
      record_t& r = records_v[idx_v[i]];
      q_min = std::min(q_min, std::min(1.0, r.p_interval * m / static_cast<double>(i + 1)));
      r.q_interval = q_min;
    }
  }
}

#endif
