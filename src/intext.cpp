#include "intext.hpp"

#include <algorithm>
#include <cassert>
#include <limits>
#include <numeric>

namespace {
  template<typename T>
  double lane_at(const T& value, size_t ix)
  {
    if constexpr (std::is_same_v<T, double>)
      return value;
    else
      return value[ix];
  }
}

Histogram::Histogram(uint64_t nbins, uint32_t hdist_th)
  : nbins(nbins)
  , width(hdist_th + 1)
  , hist_v((nbins + 1) * width, 0)
  , u_v(nbins + 1, 0)
{
  assert(hdist_th <= hdist_bound);
}

void Histogram::reset(uint64_t n)
{
  nbins = n;
  hist_v.assign((nbins + 1) * width, 0);
  u_v.assign(nbins + 1, 0);
}

void Histogram::add(uint32_t hdist, uint64_t i)
{
  assert(i < nbins);
  if (hdist < width)
    ++hist_v[(i + 1) * width + hdist];
  else
    ++u_v[i + 1];
}

void Histogram::prefix_sum()
{
  for (uint64_t i = 0; i < nbins; ++i) {
    for (uint32_t hd = 0; hd < width; ++hd)
      hist_v[(i + 1) * width + hd] += hist_v[i * width + hd];
    u_v[i + 1] += u_v[i];
  }
}

counts_t Histogram::counts(interval_t bins) const
{
  assert(bins.a <= bins.b && bins.b <= nbins);
  const uint64_t* first = hist_v.data() + bins.a * width;
  const uint64_t* last = hist_v.data() + bins.b * width;
  counts_t ci;
  for (uint32_t hd = 0; hd < width; ++hd) {
    ci.hist[hd] = last[hd] - first[hd];
    ci.v += ci.hist[hd];
  }
  ci.u = u_v[bins.b] - u_v[bins.a];
  return ci;
}

template<typename T>
IntExt<T>::IntExt(const LLH<T>& llhf, uint64_t nbins, size_t nact)
  : llhf(llhf)
  , nbins(nbins)
  , cbins(nbins)
  , nact(nact)
  , width(llhf.hdist_th + 1)
  , hist(nbins, llhf.hdist_th)
{
  assert(nact <= WIDTH);
}

template<typename T>
bool IntExt<T>::try_reset(uint64_t n)
{
  if (n > cbins) return false;
  nbins = n;
  hist.reset(nbins);
  intervals_v.clear();
  skip_v.clear();
  segments_v.clear();
  selected_lane.reset();
  ready = false;
  return true;
}

template<typename T>
void IntExt<T>::skip_mer(uint64_t i)
{
  if (i >= nbins) return;
  if (skip_v.empty()) skip_v.resize(nbins);
  skip_v[i] = true;
}

template<typename T>
double IntExt<T>::finalize(std::optional<double> d0)
{
  assert(!ready);
  hist.prefix_sum();
  if (!d0) {
    const auto t = hist.counts({0, nbins});
    d0 = llhf.mle(t.hist.data(), t.u);
  }
  segments_v.clear();
  if (skip_v.empty()) {
    if (nbins > 0) segments_v.push_back({0, nbins});
  } else {
    const auto first = skip_v.cbegin();
    const auto last = skip_v.cend();
    for (auto a = std::find(first, last, false); a != last;) {
      const auto b = std::find(a, last, true);
      segments_v.emplace_back(static_cast<uint64_t>(a - first), static_cast<uint64_t>(b - first));
      a = std::find(b, last, false);
    }
  }
  selected_lane.reset();
  ready = true;
  return *d0;
}

template<typename T>
double IntExt<T>::prepare(std::optional<double> d0)
{
  const double d = finalize(d0);
  orient_lanes(d);
  return d;
}

template<typename T>
void IntExt<T>::bind(double threshold, double d0)
{
  assert(ready);
  assert(is_valid_distance(threshold));
  assert(is_valid_distance(d0));
  if constexpr (std::is_same_v<T, double>) {
    side_v[0] = is_high_side(threshold, d0);
    const double sign = side_v[0] ? -1.0 : 1.0;
    double fdc[1 + hdist_bound + 1];
    double sdc[1 + hdist_bound + 1];
    llhf.fill_derivatives(threshold, fdc, sdc);
    for (uint32_t hd = 0; hd < width; ++hd) {
      fdc_v[0][hd] = sign * fdc[hd];
      sdc_v[0][hd] = sdc[hd];
    }
    fdc_v[0][width] = sign * fdc[width];
    sdc_v[0][width] = sdc[width];
    intervals_v.clear();
    selected_lane.reset();
  } else {
    (void)threshold;
    (void)d0;
    assert(false);
  }
}

template<typename T>
void IntExt<T>::orient_lanes(double d0)
{
  const T thresholds = llhf.get_extrema();
  const bool has_distance = is_valid_distance(d0);
  thrank_v.resize(nact);
  std::iota(thrank_v.begin(), thrank_v.end(), size_t(0));
  for (size_t ix = 0; ix < nact; ++ix)
    side_v[ix] = is_high_side(lane_at(thresholds, ix), d0);

  if constexpr (!std::is_same_v<T, double>) {
    // Within each side the most extreme threshold gets the first chance to claim a region.
    auto rank = [&](size_t ix) {
      const double t = thresholds[ix];
      return side_v[ix] && has_distance ? (2.0 * UB) - t : t;
    };
    std::sort(thrank_v.begin(), thrank_v.end(), [&](size_t a, size_t b) { return rank(a) < rank(b); });
  }

  for (size_t ix = 0; ix < nact; ++ix) {
    const double sign = side_v[ix] ? -1.0 : 1.0;
    for (uint32_t hd = 0; hd < width; ++hd) {
      fdc_v[ix][hd] = sign * lane_at(llhf.get_fdc(hd), ix);
      sdc_v[ix][hd] = lane_at(llhf.get_sdc(hd), ix);
    }
    fdc_v[ix][width] = sign * lane_at(llhf.get_fdc(), ix);
    sdc_v[ix][width] = lane_at(llhf.get_sdc(), ix);
  }
}

template<typename T>
void IntExt<T>::select_lane(size_t ix)
{
  assert(ready && ix < nact);
  if (selected_lane == ix) return;
  if (!fdps_v) fdps_v = std::make_unique_for_overwrite<double[]>(cbins + 1);
  if (!fdpmax_v) fdpmax_v = std::make_unique_for_overwrite<double[]>(cbins + 1);
  if (!fdsmin_v) fdsmin_v = std::make_unique_for_overwrite<double[]>(cbins + 1);

  const coef_t& coef = fdc_v[ix];
  fdps_v[0] = 0.0;
  fdpmax_v[0] = ninf();
  double prefix_max = ninf();
  for (uint64_t i = 1; i <= nbins; ++i) {
    const double s = dot(i, coef);
    fdps_v[i] = s;
    prefix_max = std::max(prefix_max, s);
    fdpmax_v[i] = prefix_max;
  }
  double suffix_min = pinf();
  for (uint64_t i = nbins; i > 0; --i) {
    suffix_min = std::min(suffix_min, fdps_v[i]);
    fdsmin_v[i] = suffix_min;
  }
  selected_lane = ix;
}

template<typename T>
void IntExt<T>::extract_intervals(uint64_t tau_eff, interval_t bins, size_t ix)
{
  assert(bins.a <= bins.b && bins.b <= nbins);
  if (bins.a == bins.b || bins.b - bins.a < tau_eff) return;
  select_lane(ix);
  if (skip_v.empty()) {
    extract_maximal(tau_eff, bins, {0, nbins});
    return;
  }

  auto segment =
    std::partition_point(segments_v.begin(), segments_v.end(), [&](const interval_t& range) { return range.b <= bins.a; });
  for (; segment != segments_v.end() && segment->a < bins.b; ++segment) {
    const interval_t overlap{std::max(bins.a, segment->a), std::min(bins.b, segment->b)};
    if (overlap.b - overlap.a >= tau_eff) extract_maximal(tau_eff, overlap, *segment);
  }
}

// Find maximal intervals whose oriented derivative prefix sum drops.
template<typename T>
void IntExt<T>::extract_maximal(uint64_t tau_eff, interval_t bins, interval_t segment)
{
  const double* s = fdps_v.get();
  // If the full segment qualifies, a bounded search can only keep or discard it.
  if (s[segment.b] < s[segment.a]) {
    if (bins.a == segment.a && bins.b == segment.b) intervals_v.push_back(segment);
    return;
  }

  uint64_t b_curr = bins.a;
  uint64_t b_prev = std::numeric_limits<uint64_t>::max();
  for (uint64_t a = bins.a; a <= bins.b; ++a) {
    const double fdpmax_a = a == 0 ? ninf() : fdpmax_v[a - 1];
    const double fdps_a = s[a];
    if (fdpmax_a >= fdps_a) continue;

    // A full search would pass the gap end for this start and for every later record high.
    if (bins.b < segment.b && fdsmin_v[bins.b + 1] < fdps_a) break;

    while (b_curr < bins.b && fdsmin_v[b_curr + 1] < fdps_a) {
      ++b_curr;
    }

    if (b_curr < a + tau_eff || s[b_curr] >= fdps_a || b_curr == b_prev) continue;
    if (s[b_curr] >= fdpmax_a) {
      intervals_v.emplace_back(a, b_curr);
      b_prev = b_curr;
    }
  }
}

template<typename T>
void IntExt<T>::merge_intervals(double chisq, size_t ix)
{
  if (intervals_v.empty()) {
    return;
  }
  select_lane(ix);

  interval_t current = intervals_v.front();
  size_t kept = 0;
  for (size_t i = 1; i < intervals_v.size(); ++i) {
    const interval_t next = intervals_v[i];
    if (next.a < current.b) {
      const double sdiff = second_derivative_at(current.a, ix) - second_derivative_at(next.b, ix);
      if (sdiff > 0.0) {
        const double fdiff = fdps_v[next.b] - fdps_v[current.a];
        constexpr double pseudo = 1e-7;
        const double s = ((fdiff * fdiff) + pseudo) / (sdiff + pseudo);
        if (s < chisq) {
          current.b = next.b;
          continue;
        }
      }
    }
    intervals_v[kept++] = current;
    current = next;
  }
  intervals_v[kept++] = current;
  intervals_v.resize(kept);
}

// Largest drop of the oriented first derivative inside the interval:
// Maximum over k < l of D(k) - D(l).
// D is the running sum of the per-bin derivative contributions (fdps_v). so
// Keeping the maximum of D seen before l makes this a single pass.
template<typename T>
interval_t IntExt<T>::core(interval_t bins, size_t ix)
{
  assert(ready);
  assert(bins.a < bins.b && bins.b <= nbins);
  select_lane(ix);

  double run_max = fdps_v[bins.a];
  uint64_t run_ix = bins.a;
  double best = -pinf();
  interval_t core_bins{bins.a, bins.a + 1};
  for (uint64_t l = bins.a + 1; l <= bins.b; ++l) {
    const double d = fdps_v[l];
    if (run_max - d > best) {
      best = run_max - d;
      core_bins = {run_ix, l};
    }
    if (d > run_max) {
      run_max = d;
      run_ix = l;
    }
  }
  return core_bins;
}

template class IntExt<double>;
template class IntExt<cmlane_t>;
