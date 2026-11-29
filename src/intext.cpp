#include "intext.hpp"

#include <algorithm>
#include <cassert>
#include <iterator>
#include <limits>
#include <numeric>
#include <simde/x86/avx512.h>

namespace {
  template<typename T>
  double lane_at(const T& value, size_t ix)
  {
    if constexpr (std::is_same_v<T, double>)
      return value;
    else
      return value[ix];
  }

  template<typename T>
  void add_to(T& dest, const T& source)
  {
    if constexpr (std::is_same_v<T, double>) {
      dest += source;
    } else {
      const simde__m512d a = simde_mm512_loadu_pd(dest.data());
      const simde__m512d b = simde_mm512_loadu_pd(source.data());
      simde_mm512_storeu_pd(dest.data(), simde_mm512_add_pd(a, b));
    }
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
  , hist(nbins, llhf.hdist_th)
  , fdps_v(nbins + 1)
  , sdps_v(nbins + 1)
{
  assert(nact <= WIDTH);
}

template<typename T>
bool IntExt<T>::try_reset(uint64_t n)
{
  if (n > cbins) return false;
  nbins = n;
  hist.reset(nbins);
  fdps_v.clear();
  sdps_v.clear();
  fdps_v.resize(nbins + 1);
  sdps_v.resize(nbins + 1);
  intervals_v.clear();
  skip_v.clear();
  if (!fdpmax_v.empty()) fdpmax_v.front() = T{};
  return true;
}

template<typename T>
void IntExt<T>::aggregate_mer(uint32_t hdist, uint64_t i)
{
  assert(!has_extrema());
  hist.add(hdist, i);
  const bool hit = hdist <= llhf.hdist_th;
  add_to(fdps_v[i + 1], hit ? llhf.get_fdc(hdist) : llhf.get_fdc());
  add_to(sdps_v[i + 1], hit ? llhf.get_sdc(hdist) : llhf.get_sdc());
}

template<typename T>
void IntExt<T>::skip_mer(uint64_t i)
{
  if (i >= nbins) return;
  if (skip_v.empty()) skip_v.resize(nbins);
  skip_v[i] = true;
}

template<typename T>
double IntExt<T>::prepare(std::optional<double> d_seq)
{
  assert(!has_extrema());
  hist.prefix_sum();
  if (!d_seq) {
    const auto t = hist.counts({0, nbins});
    d_seq = llhf.mle(t.hist.data(), t.u);
  }
  prefix_derivatives();
  orient_lanes(*d_seq);
  compute_extrema();
  return *d_seq;
}

template<typename T>
void IntExt<T>::prefix_derivatives()
{
  if constexpr (std::is_same_v<T, double>) {
    for (uint64_t i = 1; i <= nbins; ++i) {
      fdps_v[i] += fdps_v[i - 1];
      sdps_v[i] += sdps_v[i - 1];
    }
  } else {
    simde__m512d fdps_acc = simde_mm512_setzero_pd();
    simde__m512d sdps_acc = simde_mm512_setzero_pd();
    for (uint64_t i = 1; i <= nbins; ++i) {
      fdps_acc = simde_mm512_add_pd(fdps_acc, simde_mm512_loadu_pd(fdps_v[i].data()));
      sdps_acc = simde_mm512_add_pd(sdps_acc, simde_mm512_loadu_pd(sdps_v[i].data()));
      simde_mm512_storeu_pd(fdps_v[i].data(), fdps_acc);
      simde_mm512_storeu_pd(sdps_v[i].data(), sdps_acc);
    }
  }
}

template<typename T>
void IntExt<T>::orient_lanes(double d_seq)
{
  const T thresholds = llhf.get_extrema();
  const bool has_distance = is_valid_distance(d_seq);
  thrank_v.resize(nact);
  std::iota(thrank_v.begin(), thrank_v.end(), size_t(0));
  for (size_t ix = 0; ix < nact; ++ix)
    side_v[ix] = is_high_side(lane_at(thresholds, ix), d_seq);

  if constexpr (std::is_same_v<T, double>) {
    if (side_v.front()) {
      for (uint64_t i = 1; i <= nbins; ++i)
        fdps_v[i] = -fdps_v[i];
    }
  } else {
    // Within each side the most extreme threshold gets the first chance to claim a region.
    auto rank = [&](size_t ix) {
      const double t = thresholds[ix];
      return side_v[ix] && has_distance ? (2.0 * UB) - t : t;
    };
    std::sort(thrank_v.begin(), thrank_v.end(), [&](size_t a, size_t b) { return rank(a) < rank(b); });

    arr<double, WIDTH> sign_mask{};
    for (size_t ix = 0; ix < nact; ++ix)
      sign_mask[ix] = side_v[ix] ? -0.0 : 0.0;
    if (std::none_of(side_v.begin(), side_v.end(), [](bool high) { return high; })) return;

    const simde__m512d mask = simde_mm512_loadu_pd(sign_mask.data());
    for (uint64_t i = 1; i <= nbins; ++i) {
      const simde__m512d score = simde_mm512_loadu_pd(fdps_v[i].data());
      simde_mm512_storeu_pd(fdps_v[i].data(), simde_mm512_xor_pd(score, mask));
    }
  }
}

template<typename T>
bool IntExt<T>::has_extrema() const
{
  // The prefix scan sets its first maximum to negative infinity.
  return !fdpmax_v.empty() && lane_at(fdpmax_v.front(), 0) == ninf();
}

template<typename T>
void IntExt<T>::compute_extrema()
{
  if (fdpmax_v.empty()) {
    fdpmax_v.resize(cbins + 1);
    fdsmin_v.resize(cbins + 1);
  }

  if constexpr (std::is_same_v<T, double>) {
    fdpmax_v[0] = ninf();
    std::inclusive_scan(
      fdps_v.begin() + 1, fdps_v.end(), fdpmax_v.begin() + 1, [](double a, double b) { return std::max(a, b); });
    std::inclusive_scan(fdps_v.rbegin(),
                        fdps_v.rend() - 1,
                        std::make_reverse_iterator(fdsmin_v.begin() + nbins + 1),
                        [](double a, double b) { return std::min(a, b); });
  } else {
    simde__m512d prefix_max = simde_mm512_set1_pd(ninf());
    simde__m512d suffix_min = simde_mm512_set1_pd(pinf());
    simde_mm512_storeu_pd(fdpmax_v[0].data(), prefix_max);
    for (uint64_t i = 1; i <= nbins; ++i) {
      const uint64_t j = nbins + 1 - i;
      prefix_max = simde_mm512_max_pd(prefix_max, simde_mm512_loadu_pd(fdps_v[i].data()));
      suffix_min = simde_mm512_min_pd(suffix_min, simde_mm512_loadu_pd(fdps_v[j].data()));
      simde_mm512_storeu_pd(fdpmax_v[i].data(), prefix_max);
      simde_mm512_storeu_pd(fdsmin_v[j].data(), suffix_min);
    }
  }
}

template<typename T>
void IntExt<T>::extract_intervals(uint64_t tau_eff, interval_t bins, size_t ix)
{
  assert(has_extrema());
  assert(bins.a <= bins.b && bins.b <= nbins);
  if (bins.a == bins.b) return;
  if (skip_v.empty()) {
    extract_maximal(tau_eff, bins, ix);
    return;
  }

  const auto first = skip_v.cbegin();
  const auto last = first + bins.b;
  auto a = first + bins.a;
  while (a != last) {
    const auto b = std::find(a, last, true);
    if (a != b) extract_maximal(tau_eff, {static_cast<uint64_t>(a - first), static_cast<uint64_t>(b - first)}, ix);
    a = std::find(b, last, false);
  }
}

// Find maximal intervals whose oriented derivative prefix sum drops.
template<typename T>
void IntExt<T>::extract_maximal(uint64_t tau_eff, interval_t bins, size_t ix)
{
  auto score = [&](uint64_t i) { return lane_at(fdps_v[i], ix); };
  if (bins.b >= bins.a + tau_eff && score(bins.b) < score(bins.a)) {
    intervals_v.emplace_back(bins.a, bins.b);
    return;
  }

  uint64_t b_curr = bins.a;
  uint64_t b_prev = std::numeric_limits<uint64_t>::max();
  for (uint64_t a = bins.a; a <= bins.b; ++a) {
    const double fdpmax_a = a == 0 ? ninf() : lane_at(fdpmax_v[a - 1], ix);
    const double fdps_a = score(a);
    if (fdpmax_a >= fdps_a) continue;

    while (b_curr < bins.b && lane_at(fdsmin_v[b_curr + 1], ix) < fdps_a) {
      ++b_curr;
    }

    if (b_curr < a + tau_eff || score(b_curr) >= fdps_a || b_curr == b_prev) continue;
    if (score(b_curr) >= fdpmax_a) {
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

  interval_t current = intervals_v.front();
  size_t kept = 0;
  for (size_t i = 1; i < intervals_v.size(); ++i) {
    const interval_t next = intervals_v[i];
    const double fdiff = lane_at(fdps_v[next.b], ix) - lane_at(fdps_v[current.a], ix);
    const double sdiff = lane_at(sdps_v[current.a], ix) - lane_at(sdps_v[next.b], ix);
    constexpr double pseudo = 1e-7;
    const double s = ((fdiff * fdiff) + pseudo) / (sdiff + pseudo);
    if (s < chisq && next.a < current.b) {
      current.b = next.b;
    } else {
      intervals_v[kept++] = current;
      current = next;
    }
  }
  intervals_v[kept++] = current;
  intervals_v.resize(kept);
}

template class IntExt<double>;
template class IntExt<cmlane_t>;
