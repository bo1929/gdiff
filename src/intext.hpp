#ifndef _INTEXT_HPP
#define _INTEXT_HPP

#include "llh.hpp"
#include <optional>

struct counts_t
{
  arr<uint64_t, hdist_bound + 1> hist{};
  uint64_t u = 0; // misses
  uint64_t v = 0; // total hits
};

class Histogram
{
public:
  Histogram(uint64_t nbins, uint32_t hdist_th);

  void reset(uint64_t nbins);
  void add(uint32_t hdist, uint64_t i);
  void prefix_sum();
  [[nodiscard]] counts_t counts(interval_t bins) const;

private:
  uint64_t nbins;
  uint32_t width;
  vec<uint64_t> hist_v;
  vec<uint64_t> u_v;
};

template<typename T>
class IntExt
{
  static constexpr size_t WIDTH = std::is_same_v<T, double> ? 1 : rwidth;

public:
  IntExt(const LLH<T>& llhf, uint64_t nbins, size_t nact = WIDTH);

  // Reuse the scan storage if it can hold the new number of bins.
  bool try_reset(uint64_t nbins);
  void aggregate_mer(uint32_t hdist, uint64_t i);
  void skip_mer(uint64_t i);
  double prepare(std::optional<double> d_seq = std::nullopt);
  // Clear between lanes. Extraction can append results from multiple gaps in the current lane.
  void clear_intervals() { intervals_v.clear(); }
  void extract_intervals(uint64_t tau_eff, interval_t bins, size_t ix = 0);
  void merge_intervals(double chisq, size_t ix = 0);
  const vec<interval_t>& get_intervals_v() const { return intervals_v; }
  const vec<size_t>& get_thrank_v() const { return thrank_v; }
  bool is_high_lane(size_t ix) const { return side_v[ix]; }
  bool is_skip(uint64_t i) const { return !skip_v.empty() && skip_v[i]; }
  [[nodiscard]] counts_t counts(interval_t bins) const { return hist.counts(bins); }
  uint64_t get_nbins() const { return nbins; }
  const vec<T>& get_fdps_v() const { return fdps_v; }
  const vec<T>& get_sdps_v() const { return sdps_v; }

private:
  void prefix_derivatives();
  void orient_lanes(double d_seq);
  bool has_extrema() const;
  void compute_extrema();
  void extract_maximal(uint64_t tau_eff, interval_t bins, size_t ix);

  const LLH<T>& llhf;
  uint64_t nbins;
  const uint64_t cbins;
  const size_t nact;
  Histogram hist;
  vec<T> fdps_v;             // first derivative prefix sum, C[0] = 0
  vec<T> sdps_v;             // second derivative prefix sum, S[0] = 0
  vec<T> fdpmax_v;           // prefix maxima of C
  vec<T> fdsmin_v;           // suffix minima of C
  vec<size_t> thrank_v;      // lanes in extraction order
  arr<bool, WIDTH> side_v{}; // T : high side, F : low side (or invalid?)
  vec<interval_t> intervals_v;
  vec<bool> skip_v; // lazily allocated per-bin breaks for ambiguous k-mers
};

#endif
