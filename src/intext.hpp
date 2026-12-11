#ifndef _INTEXT_HPP
#define _INTEXT_HPP

#include "llh.hpp"
#include <cassert>
#include <memory>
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

  const uint64_t* row(uint64_t i) const { return hist_v.data() + (i * width); }
  uint64_t get_u(uint64_t i) const { return u_v[i]; }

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

  bool try_reset(uint64_t nbins);
  void aggregate_mer(uint32_t hdist, uint64_t i)
  {
    assert(!ready);
    hist.add(hdist, i);
  }
  void skip_mer(uint64_t i);
  double finalize(std::optional<double> d0 = std::nullopt);
  double prepare(std::optional<double> d0 = std::nullopt);
  void bind(double threshold, double d0);
  const vec<interval_t>& segments() const { return segments_v; }
  // Clear between lanes. Extraction can append results from multiple gaps in the current lane.
  void clear_intervals() { intervals_v.clear(); }
  void extract_intervals(uint64_t tau_eff, interval_t bins, size_t ix = 0);
  void merge_intervals(double chisq, size_t ix = 0);
  interval_t core(interval_t bins, size_t ix = 0);
  const vec<interval_t>& get_intervals_v() const { return intervals_v; }
  const vec<size_t>& get_thrank_v() const { return thrank_v; }
  bool is_high_lane(size_t ix) const { return side_v[ix]; }
  bool is_skip(uint64_t i) const { return !skip_v.empty() && skip_v[i]; }
  [[nodiscard]] counts_t counts(interval_t bins) const { return hist.counts(bins); }
  uint64_t get_nbins() const { return nbins; }
  double first_derivative_at(uint64_t i, size_t ix) const { return dot(i, fdc_v[ix]); }
  double second_derivative_at(uint64_t i, size_t ix) const { return dot(i, sdc_v[ix]); }

private:
  // Coefficients by Hamming distance up to the threshold, then the miss coefficient at index width.
  using coef_t = arr<double, 1 + hdist_bound + 1>;

  double dot(uint64_t i, const coef_t& coef) const
  {
    const uint64_t* row = hist.row(i);
    double sum = static_cast<double>(hist.get_u(i)) * coef[width];
    for (uint32_t hd = 0; hd < width; ++hd)
      sum += static_cast<double>(row[hd]) * coef[hd];
    return sum;
  }
  void orient_lanes(double d0);
  void select_lane(size_t ix);
  void extract_maximal(uint64_t tau_eff, interval_t bins, interval_t segment);

  const LLH<T>& llhf;
  uint64_t nbins;
  const uint64_t cbins;
  const size_t nact;
  const uint32_t width;
  Histogram hist;
  arr<coef_t, WIDTH> fdc_v{};
  arr<coef_t, WIDTH> sdc_v{};
  std::unique_ptr<double[]> fdps_v;
  std::unique_ptr<double[]> fdpmax_v;
  std::unique_ptr<double[]> fdsmin_v;
  std::optional<size_t> selected_lane;
  bool ready = false;
  vec<size_t> thrank_v;
  arr<bool, WIDTH> side_v{};
  vec<interval_t> intervals_v;
  vec<bool> skip_v;           // lazily allocated per-bin breaks for ambiguous k-mers
  vec<interval_t> segments_v; // maximal runs of bins without a break
};

#endif
