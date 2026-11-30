#include "enc.hpp"

// A=0, C=1, G=2, T=3; a=0, c=1, g=2, t=3
constinit const std::array<uint8_t, 256> SEQ_NT4_TABLE = [] {
  std::array<uint8_t, 256> CNT4{};
  CNT4.fill(4);
  CNT4['A'] = CNT4['a'] = 0;
  CNT4['C'] = CNT4['c'] = 1;
  CNT4['G'] = CNT4['g'] = 2;
  CNT4['T'] = CNT4['t'] = 3;
  return CNT4;
}();

const std::array<uint64_t, 4> NT4_LR_TABLE = {
  0,          // A: 00
  1,          // C: 01
  4294967296, // G: 10 (1 << 32)
  4294967297  // T: 11
};

const std::array<uint64_t, 4> NT4_BP_TABLE = {
  0, // A: 00
  1, // C: 01
  2, // G: 10
  3  // T: 11
};
