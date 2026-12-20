#ifndef _BUCKETS_HPP
#define _BUCKETS_HPP

#include "enc.hpp"
#include "msg.hpp"
#include "serialize.hpp"
#include "types.hpp"
#include <limits>
#include <ostream>
#include <utility>

inline uint64_t pack_key(uint32_t bix, enc_t enc) noexcept
{
  return (static_cast<uint64_t>(bix) << 32) | static_cast<uint64_t>(enc);
}

inline uint32_t key_bix(uint64_t key) noexcept { return static_cast<uint32_t>(key >> 32); }

inline enc_t key_enc(uint64_t key) noexcept { return static_cast<enc_t>(key & 0xffffffffull); }

inline uint32_t bucket_hdist_min(const enc_t* ix1, const enc_t* ix2, const enc_t enc)
{
  uint32_t hdist_min = std::numeric_limits<uint32_t>::max();
  for (; ix1 < ix2; ++ix1) {
    const uint32_t hdist = popcount_lr32((*ix1) ^ enc);
    hdist_min = hdist < hdist_min ? hdist : hdist_min;
  }
  return hdist_min;
}

class Buckets
{
public:
  Buckets() = default;
  Buckets(const Buckets&) = delete;
  Buckets& operator=(const Buckets&) = delete;
  Buckets(Buckets&& other) noexcept { swap(other); }
  Buckets& operator=(Buckets&& other) noexcept
  {
    swap(other);
    return *this;
  }

  void swap(Buckets& other) noexcept;
  void build(uint32_t nrows, vec<uint64_t>&& keys_v);
  void save(std::ostream& os) const;
  void view(const char*& p, const char* end, uint32_t nrows);
  static const char* skip(const char* p, const char* end);
  static uint64_t get_byte_size(uint64_t nkmers, uint64_t nnonempty, uint32_t nrows);

  // Entry range of bucket bix; false when out of range or empty.
  bool range(uint32_t bix, const enc_t*& beg, const enc_t*& end) const noexcept
  {
    if (bix >= nrows) return false;
    const uint64_t word = bitmap[bix >> 6];
    const uint64_t bit = uint64_t(1) << (bix & 63);
    if (!(word & bit)) return false;
    const uint32_t rank = brank[bix >> 6] + static_cast<uint32_t>(__builtin_popcountll(word & (bit - 1)));
    beg = enc + start[rank];
    end = enc + start[rank + 1];
    return true;
  }

  void prefetch(uint32_t bix) const noexcept
  {
    if (bix >= nrows) return;
    __builtin_prefetch(&bitmap[bix >> 6], 0, 3);
    __builtin_prefetch(&brank[bix >> 6], 0, 3);
  }

  bool is_nonempty(uint32_t bix) const noexcept
  {
    if (bix >= nrows) return false;
    return (bitmap[bix >> 6] >> (bix & 63)) & 1ull;
  }

  [[nodiscard]] uint64_t get_nkmers() const noexcept { return nkmers; }
  [[nodiscard]] uint64_t get_nnonempty() const noexcept { return nnonempty; }
  [[nodiscard]] uint32_t get_nrows() const noexcept { return nrows; }
  [[nodiscard]] bool is_empty() const noexcept { return bitmap == nullptr; }

private:
  // Point the accessors at either the owned vectors or the borrowed buffer.
  void bind() noexcept;
  void set_nrows(uint32_t n) noexcept { nrows = n; }

  uint32_t nrows = 0;
  uint64_t nkmers = 0;
  uint64_t nnonempty = 0;
  uint64_t nblocks = 0;
  const uint64_t* bitmap = nullptr;
  const uint32_t* brank = nullptr;
  const uint32_t* start = nullptr;
  const enc_t* enc = nullptr;
  // Populated by build(); empty for a borrowed view.
  vec<uint64_t> bitmap_v;
  vec<uint32_t> brank_v;
  vec<uint32_t> start_v;
  vec<enc_t> enc_v;
};

#endif
