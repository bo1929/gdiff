#include "qpack.hpp"

#include "enc.hpp"

void pack_sequence(const char* seq, uint64_t len, packed_seq_t& out)
{
  out.len = len;
  out.enmers = 0;
  out.bases.assign((len + 31) / 32, 0);
  out.nbits.assign((len + 63) / 64, 0);
  for (uint64_t i = 0; i < len; ++i) {
    const uint8_t code = SEQ_NT4_TABLE[static_cast<uint8_t>(seq[i])];
    if (code < 4)
      out.bases[i >> 5] |= static_cast<uint64_t>(code) << (2 * (i & 31));
    else
      out.nbits[i >> 6] |= uint64_t(1) << (i & 63);
  }
}

void decode_range(const packed_seq_t& p, uint64_t start, uint64_t count, char* out)
{
  static constexpr char nt4[] = "ACGT";
  for (uint64_t i = 0; i < count; ++i) {
    const uint64_t pos = start + i;
    if ((p.nbits[pos >> 6] >> (pos & 63)) & 1)
      out[i] = 'N';
    else
      out[i] = nt4[(p.bases[pos >> 5] >> (2 * (pos & 31))) & 3];
  }
}

void build_skip_bins(packed_seq_t& p, uint32_t tol_len, uint64_t bin_shift)
{
  p.skip_bins.clear();
  uint32_t run = 0;
  uint32_t last_bin = UINT32_MAX;
  for (uint64_t i = 0; i < p.len; ++i) {
    if (((p.nbits[i >> 6] >> (i & 63)) & 1) == 0) {
      run = 0;
      continue;
    }
    if (++run > tol_len) {
      const uint32_t bin = static_cast<uint32_t>(i >> bin_shift);
      if (bin != last_bin) {
        p.skip_bins.push_back(bin);
        last_bin = bin;
      }
    }
  }
}
