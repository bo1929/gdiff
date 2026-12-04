#ifndef _QPACK_HPP
#define _QPACK_HPP

#include "types.hpp"

#include <cstdint>

// A query sequence packed at two bits per base, with a one-bit ambiguity mask.
// A/C/G/T keep their NT4 codes (0..3); every other input base is marked in nbits
// and decodes as 'N'. The representation is reference-independent and read-only.
struct packed_seq_t
{
  uint64_t len = 0;
  uint64_t enmers = 0;
  vec<uint64_t> bases;     // four bases per uint64_t, low bits first
  vec<uint64_t> nbits;     // one ambiguity bit per base
  vec<uint32_t> skip_bins; // bins after a long ambiguous run, for IntExt::skip_mer
};

void pack_sequence(const char* seq, uint64_t len, packed_seq_t& out);
void decode_range(const packed_seq_t& p, uint64_t start, uint64_t count, char* out);
void build_skip_bins(packed_seq_t& p, uint32_t tol_len, uint64_t bin_shift);

#endif
