// Parity / timing tool for the HDZero front end.
//   front_parity <capture.sigmf-data (ci16)> <fs_hz> <offset_hz> <out_dir> [reps]
// Writes <out_dir>/y27.c64 (complex64), Z.c128, H.c128 (complex128, nsym x 889 row-major) and meta.json
// (nsym, starts, p0, ok, timings in ms: best of `reps` runs, single thread).
#include <algorithm>
#include <chrono>
#include <cstdint>
#include <cstdio>
#include <string>
#include <vector>

#include "front.hpp"

static double now_ms() {
  return std::chrono::duration<double, std::milli>(std::chrono::steady_clock::now().time_since_epoch()).count();
}

int main(int argc, char** argv) {
  if (argc < 5) {
    std::fprintf(stderr, "usage: %s <ci16 file> <fs_hz> <offset_hz> <out_dir> [reps]\n", argv[0]);
    return 2;
  }
  const std::string path = argv[1], out = argv[4];
  const double fs = std::stod(argv[2]), off = std::stod(argv[3]);
  const int reps = argc > 5 ? std::max(1, std::atoi(argv[5])) : 1;
  FILE* f = std::fopen(path.c_str(), "rb");
  if (!f) { std::perror(path.c_str()); return 1; }
  std::fseek(f, 0, SEEK_END);
  const long bytes = std::ftell(f);
  std::fseek(f, 0, SEEK_SET);
  std::vector<int16_t> raw((size_t)bytes / 2);
  if (std::fread(raw.data(), 2, raw.size(), f) != raw.size()) { std::fclose(f); return 1; }
  std::fclose(f);
  const size_t n = raw.size() / 2;
  std::vector<std::complex<float>> x(n);
  for (size_t i = 0; i < n; i++) x[i] = std::complex<float>((float)raw[2 * i], (float)raw[2 * i + 1]);

  double t_rs = 1e30, t_dm = 1e30;
  std::vector<std::complex<float>> y;
  hdz::FrontResultD r;
  hdz::FrontWorkspace ws;
  for (int k = 0; k < reps; k++) {
    double t0 = now_ms();
    y = hdz::to_27msps(x.data(), n, fs, off);
    double t1 = now_ms();
    hdz::demod_iq_d(y.data(), y.size(), r, ws);
    double t2 = now_ms();
    t_rs = std::min(t_rs, t1 - t0);
    t_dm = std::min(t_dm, t2 - t1);
  }
  // float-output API timing (what callers use)
  double t_api = 1e30, t_fresh = 1e30;
  hdz::FrontResult rf;
  for (int k = 0; k < reps; k++) {
    double t0 = now_ms();
    hdz::demod_iq(y.data(), y.size(), rf, ws);          // reused workspace + result (live stream)
    double t1 = now_ms();
    hdz::FrontResult rf2 = hdz::demod_iq(y.data(), y.size());   // fresh buffers every call
    double t2 = now_ms();
    t_api = std::min(t_api, t1 - t0);
    t_fresh = std::min(t_fresh, t2 - t1);
  }
  auto wr = [&](const std::string& name, const void* p, size_t sz) {
    FILE* g = std::fopen((out + "/" + name).c_str(), "wb");
    std::fwrite(p, 1, sz, g);
    std::fclose(g);
  };
  wr("y27.c64", y.data(), y.size() * sizeof(y[0]));
  wr("Z.c128", r.Z.data(), r.Z.size() * sizeof(r.Z[0]));
  wr("H.c128", r.H.data(), r.H.size() * sizeof(r.H[0]));
  FILE* g = std::fopen((out + "/meta.json").c_str(), "w");
  std::fprintf(g, "{\"ok\": %s, \"nsym\": %d, \"p0\": %d, \"starts\": [", r.ok ? "true" : "false", r.nsym, r.p0);
  for (size_t i = 0; i < r.starts.size(); i++) std::fprintf(g, "%s%d", i ? ", " : "", r.starts[i]);
  std::fprintf(g, "], \"ms_to27\": %.3f, \"ms_demod\": %.3f, \"ms_demod_api\": %.3f, \"ms_demod_fresh\": %.3f, \"n27\": %zu}\n", t_rs, t_dm,
               t_api, t_fresh, y.size());
  std::fclose(g);
  std::printf("ok=%d nsym=%d p0=%d starts=%zu  to_27msps %.1f ms  demod_iq_d %.1f ms  demod_iq %.1f ms (fresh buffers %.1f ms)\n",
              (int)r.ok, r.nsym, r.p0, r.starts.size(), t_rs, t_dm, t_api, t_fresh);
  return 0;
}
