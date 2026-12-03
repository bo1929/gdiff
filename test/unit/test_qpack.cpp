#include "doctest/doctest.h"
#include "qpack.hpp"

#include <string>
#include <vector>

namespace {
  std::string normalize(const std::string& seq)
  {
    std::string out;
    out.reserve(seq.size());
    for (const char c : seq) {
      switch (c) {
        case 'A':
        case 'a':
          out += 'A';
          break;
        case 'C':
        case 'c':
          out += 'C';
          break;
        case 'G':
        case 'g':
          out += 'G';
          break;
        case 'T':
        case 't':
          out += 'T';
          break;
        default:
          out += 'N';
          break;
      }
    }
    return out;
  }
}

TEST_SUITE("packed query")
{

  TEST_CASE("pack and decode round-trip")
  {
    const std::string seq = "ACGTacgtNNRYacgt0123ACGTACGTACGTACGTACGTACGTACGT";
    packed_seq_t p;
    pack_sequence(seq.data(), seq.size(), p);
    CHECK(p.len == seq.size());
    CHECK(p.bases.size() == (seq.size() + 31) / 32);
    CHECK(p.nbits.size() == (seq.size() + 63) / 64);

    std::string decoded(seq.size(), '\0');
    decode_range(p, 0, seq.size(), decoded.data());
    CHECK(decoded == normalize(seq));
  }

  TEST_CASE("decode ranges at word boundaries")
  {
    std::string seq;
    for (int i = 0; i < 200; ++i) {
      const char bases[] = "ACGTN";
      seq += bases[i % 5];
    }
    packed_seq_t p;
    pack_sequence(seq.data(), seq.size(), p);
    const std::string expected = normalize(seq);
    for (const uint64_t start : {0u, 1u, 31u, 32u, 63u, 64u, 127u, 128u}) {
      for (const uint64_t count : {0u, 1u, 3u, 32u, 65u}) {
        if (start + count > seq.size()) continue;
        std::string got(count, '\0');
        decode_range(p, start, count, got.data());
        CHECK(got == expected.substr(start, count));
      }
    }
  }

  TEST_CASE("empty and short sequences")
  {
    packed_seq_t empty;
    pack_sequence(nullptr, 0, empty);
    CHECK(empty.len == 0);
    CHECK(empty.bases.empty());
    CHECK(empty.nbits.empty());

    packed_seq_t one;
    pack_sequence("N", 1, one);
    char c = '\0';
    decode_range(one, 0, 1, &c);
    CHECK(c == 'N');
  }

} // TEST_SUITE
