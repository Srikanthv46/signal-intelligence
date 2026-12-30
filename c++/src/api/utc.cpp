// ISO-8601 UTC times of the response (python datetime.fromisoformat), shared by EmitterTracker and WifiJudge.
#include "api/utc.hpp"

#include <cstdio>
#include <string>

namespace si::utc {

// days from 1970-01-01 of a civil date (H. Hinnant)
static int64_t days_from_civil(int64_t y, unsigned m, unsigned d) {
  y -= m <= 2;
  const int64_t era = (y >= 0 ? y : y - 399) / 400;
  const unsigned yoe = static_cast<unsigned>(y - era * 400);
  const unsigned doy = (153 * (m + (m > 2 ? -3 : 9)) + 2) / 5 + d - 1;
  const unsigned doe = yoe * 365 + yoe / 4 - yoe / 100 + doy;
  return era * 146097 + static_cast<int64_t>(doe) - 719468;
}

// datetime.fromisoformat (with "Z" read as +00:00) -> seconds since the epoch, UTC
std::optional<double> parse_utc(const Json& v) {
  if (!v.is_string()) return std::nullopt;
  std::string s = v.get<std::string>();
  if (s.empty()) return std::nullopt;
  int Y, M, D, h = 0, m = 0, n = 0;
  if (std::sscanf(s.c_str(), "%4d-%2d-%2d", &Y, &M, &D) != 3) return std::nullopt;
  double sec = 0.0;
  size_t p = 10;
  if (p < s.size() && (s[p] == 'T' || s[p] == ' ')) {
    if (std::sscanf(s.c_str() + p + 1, "%2d:%2d:%2d%n", &h, &m, &n, &n) < 2) return std::nullopt;
    int ss = 0;
    std::sscanf(s.c_str() + p + 1, "%2d:%2d:%2d", &h, &m, &ss);
    sec = ss;
    p = s.find_first_of("+-Z", p + 1);
    const size_t dot = s.find('.', 11);
    if (dot != std::string::npos && (p == std::string::npos || dot < p)) {
      const std::string frac = s.substr(dot, (p == std::string::npos ? s.size() : p) - dot);
      sec += std::stod("0" + frac);
    }
  } else {
    p = std::string::npos;
  }
  double off = 0.0;
  if (p != std::string::npos && s[p] != 'Z') {
    int oh = 0, om = 0;
    std::sscanf(s.c_str() + p + 1, "%2d:%2d", &oh, &om);
    off = (s[p] == '-' ? -1.0 : 1.0) * (oh * 3600 + om * 60);
  }
  return static_cast<double>(days_from_civil(Y, static_cast<unsigned>(M), static_cast<unsigned>(D))) * 86400.0 +
         h * 3600.0 + m * 60.0 + sec - off;
}

}  // namespace si::utc
