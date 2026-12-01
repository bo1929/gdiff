#ifndef _WINDOWS_HPP
#define _WINDOWS_HPP

#include "msg.hpp"
#include "types.hpp"
#include <algorithm>
#include <cassert>
#include <cstdint>
#include <random>

template<typename T>
[[nodiscard]] inline slice_t<T> pick_slice(const slice_t<T>& view, const vec<T>& owned) noexcept
{
  return view.data ? view : slice_t<T>{owned.data(), owned.size()};
}

// Window metadata; the payload arrays alongside share its index.
struct window_t
{
  str qid;
  uint64_t start = 0;     // 0-based k-mer start in the source sequence
  uint64_t end = 0;       // exclusive k-mer end
  uint32_t nvalid_fw = 0; // valid (non-ambiguous) k-mers in the window
  uint32_t nvalid_rc = 0; // same on the reverse strand; 0 when canonical
};

struct hash_pool_t
{
  vec<uint64_t> hashes_v;
  vec<uint16_t> win_ix_v;
  slice_t<uint64_t> hashes_view;
  slice_t<uint16_t> win_ix_view;

  void clear()
  {
    hashes_v.clear();
    win_ix_v.clear();
    hashes_view = {};
    win_ix_view = {};
  }

  [[nodiscard]] uint64_t size() const noexcept { return pick_slice(hashes_view, hashes_v).n; }
  [[nodiscard]] const uint64_t* hashes_ptr() const noexcept { return pick_slice(hashes_view, hashes_v).data; }
  [[nodiscard]] const uint16_t* win_ix_ptr() const noexcept { return pick_slice(win_ix_view, win_ix_v).data; }
};

struct seq_pack_t
{
  vec<uint64_t> packed_v;
  vec<uint64_t> nmask_v;
  vec<uint64_t> boffset_v; // nwins + 1 entries
  slice_t<uint64_t> packed_view;
  slice_t<uint64_t> nmask_view;
  slice_t<uint64_t> boffset_view;

  [[nodiscard]] const uint64_t* packed_ptr() const noexcept { return pick_slice(packed_view, packed_v).data; }
  [[nodiscard]] const uint64_t* nmask_ptr() const noexcept
  {
    if (nmask_view.data != nullptr) return nmask_view.data;
    return nmask_v.empty() ? nullptr : nmask_v.data();
  }
  [[nodiscard]] const uint64_t* boffset_ptr() const noexcept { return pick_slice(boffset_view, boffset_v).data; }
  void unpack(uint64_t wi, str& cseq) const;
};

struct window_sample_t
{
  vec<window_t> wins_v;
  hash_pool_t pool_fw;
  hash_pool_t pool_rc; // empty when canonical
  seq_pack_t packs;
};

struct window_plan_t
{
  struct source_t
  {
    uint64_t bix = 0; // index into the caller's source list
    uint64_t enmers = 0;
    vec<uint64_t> starts_v;
  };

  vec<source_t> sources_v;
  uint64_t nwinmers = 0; // the window span in k-mers, rounded up to whole bins

  [[nodiscard]] uint64_t nwins() const
  {
    uint64_t n = 0;
    for (const source_t& src : sources_v)
      n += src.starts_v.size();
    return n;
  }
};

// Convert zero-based half-open bins to one-based inclusive base coordinates.
inline interval_t bins_to_coord(interval_t bins, uint64_t bin_shift, uint64_t enmers, uint32_t k)
{
  assert(bins.a < bins.b);
  const uint64_t a = (bins.a << bin_shift) + 1;
  const uint64_t b = std::min(bins.b << bin_shift, enmers) + k - 1;
  return {a, b};
}

inline uint64_t tau_in_bins(uint64_t tau, uint64_t bin_shift) noexcept
{
  const uint64_t bin_size = uint64_t(1) << bin_shift;
  return std::max<uint64_t>(1, (tau + bin_size - 1) >> bin_shift) << bin_shift;
}

inline uint64_t ceil_bins(uint64_t len, uint64_t bin_shift) { return (len + (uint64_t(1) << bin_shift) - 1) >> bin_shift; }

inline bool validate_binning(uint64_t bin_shift, uint64_t tau)
{
  bool is_invalid = false;
  if (bin_shift > 16) {
    is_invalid = true;
    error_msg("--bin-shift must be in [0, 16]; got ", bin_shift);
  }
  const uint64_t bin_size = (bin_shift <= 16) ? (uint64_t(1) << bin_shift) : 0;
  if (tau && bin_size > tau) {
    is_invalid = true;
    error_msg("--bin-shift gives a bin size of ", bin_size, ", which exceeds -l ", tau);
  }
  return !is_invalid;
}

window_plan_t make_window_plan(const vec<uint64_t>& len_v,
                               uint64_t k,
                               uint64_t tau,
                               uint64_t bin_shift,
                               uint64_t sample_size,
                               std::mt19937& rng);

#endif
