// Ranging codes of the other GNSS systems (research; python: receivers/gnss/codes.py).
#include "receivers/gnss/codes.hpp"

namespace si::rx::gnss {

const std::map<int, const char*>& navic_l5_g2() {
  static const std::map<int, const char*> m = {
      {1, "1110100111"}, {2, "0000100110"}, {3, "1000110100"}, {4, "0101110010"}, {5, "1110110000"},
      {6, "0001101011"}, {7, "0000010100"}, {8, "0100110000"}, {9, "0010011000"}, {10, "1101100100"},
      {11, "0001001100"}, {12, "1101111100"}, {13, "1011010010"}, {14, "0111101010"}};
  return m;
}

const std::set<int>& b1i_geo() {
  static const std::set<int> s = {1, 2, 3, 4, 5, 59, 60, 61, 62, 63};
  return s;
}

const std::map<int, std::vector<int>>& b1i_taps() {
  static const std::map<int, std::vector<int>> m = {
      {1, {1, 3}}, {2, {1, 4}}, {3, {1, 5}}, {4, {1, 6}}, {5, {1, 8}}, {6, {1, 9}}, {7, {1, 10}}, {8, {1, 11}},
      {9, {2, 7}}, {10, {3, 4}}, {11, {3, 5}}, {12, {3, 6}}, {13, {3, 8}}, {14, {3, 9}}, {15, {3, 10}},
      {16, {3, 11}}, {17, {4, 5}}, {18, {4, 6}}, {19, {4, 8}}, {20, {4, 9}}, {21, {4, 10}}, {22, {4, 11}},
      {23, {5, 6}}, {24, {5, 8}}, {25, {5, 9}}, {26, {5, 10}}, {27, {5, 11}}, {28, {6, 8}}, {29, {6, 9}},
      {30, {6, 10}}, {31, {6, 11}}, {32, {8, 9}}, {33, {8, 10}}, {34, {8, 11}}, {35, {9, 10}}, {36, {9, 11}},
      {37, {10, 11}}, {38, {1, 2, 7}}, {39, {1, 3, 4}}, {40, {1, 3, 6}}, {41, {1, 3, 8}}, {42, {1, 3, 10}},
      {43, {1, 3, 11}}, {44, {1, 4, 5}}, {45, {1, 4, 9}}, {46, {1, 5, 6}}, {47, {1, 5, 8}}, {48, {1, 5, 10}},
      {49, {1, 5, 11}}, {50, {1, 6, 9}}, {51, {1, 8, 9}}, {52, {1, 9, 10}}, {53, {1, 9, 11}}, {54, {2, 3, 7}},
      {55, {2, 5, 7}}, {56, {2, 7, 9}}, {57, {3, 4, 5}}, {58, {3, 4, 9}}, {59, {3, 5, 6}}, {60, {3, 5, 8}},
      {61, {3, 5, 10}}, {62, {3, 5, 11}}, {63, {3, 6, 9}}};
  return m;
}

std::vector<uint8_t> navic_l5_code(int prn) {
  int g1[10], g2[10];
  const char* st = navic_l5_g2().at(prn);
  for (int i = 0; i < 10; ++i) {
    g1[i] = 1;
    g2[i] = st[9 - i] - '0';   // the string's first character in stage 10
  }
  std::vector<uint8_t> out(1023);
  for (int n = 0; n < 1023; ++n) {
    out[n] = static_cast<uint8_t>(g1[9] ^ g2[9]);
    const int f1 = g1[2] ^ g1[9];
    const int f2 = g2[1] ^ g2[2] ^ g2[5] ^ g2[7] ^ g2[8] ^ g2[9];
    for (int i = 9; i > 0; --i) g1[i] = g1[i - 1], g2[i] = g2[i - 1];
    g1[0] = f1;
    g2[0] = f2;
  }
  return out;
}

std::vector<uint8_t> b1i_code(int prn) {
  int g1[11], g2[11];
  for (int i = 0; i < 11; ++i) g1[i] = g2[i] = (i % 2);   // 01010101010, stage 1 first
  const auto& taps = b1i_taps().at(prn);
  std::vector<uint8_t> out(kB1IChips);
  for (int n = 0; n < kB1IChips; ++n) {
    int o = g1[10];
    for (int t : taps) o ^= g2[t - 1];
    out[n] = static_cast<uint8_t>(o);
    const int f1 = g1[0] ^ g1[6] ^ g1[7] ^ g1[8] ^ g1[9] ^ g1[10];
    const int f2 = g2[0] ^ g2[1] ^ g2[2] ^ g2[3] ^ g2[4] ^ g2[7] ^ g2[8] ^ g2[10];
    for (int i = 10; i > 0; --i) g1[i] = g1[i - 1], g2[i] = g2[i - 1];
    g1[0] = f1;
    g2[0] = f2;
  }
  return out;
}

std::vector<uint8_t> glonass_code() {
  int s[9];
  for (int& v : s) v = 1;
  std::vector<uint8_t> out(kGloChips);
  for (int n = 0; n < kGloChips; ++n) {
    out[n] = static_cast<uint8_t>(s[6]);
    const int f = s[4] ^ s[8];
    for (int i = 8; i > 0; --i) s[i] = s[i - 1];
    s[0] = f;
  }
  return out;
}

}  // namespace si::rx::gnss
