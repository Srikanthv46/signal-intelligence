// C API of the bench HDZero live decoder (hdz_live.h).
#include <cmath>
#include <cstdio>
#include <cstdlib>
#include <cstring>
#include <fstream>
#include <memory>
#include <sstream>
#include <string>

#include "hdz_live.h"
#include "repair.hpp"

struct hdz_live {
  std::unique_ptr<hdz::Decoder> dec;
  hdz::Picture pic;
  std::string meta;
};

static char* dup(const std::string& s) {
  char* p = static_cast<char*>(std::malloc(s.size() + 1));
  std::memcpy(p, s.c_str(), s.size() + 1);
  return p;
}

// a 1-D uint8 .npy (numpy's own format, version 1/2/3)
static bool load_npy_u8(const char* path, std::vector<uint8_t>& out, std::string& err) {
  std::ifstream f(path, std::ios::binary);
  if (!f) { err = std::string("cannot open ") + path; return false; }
  char magic[8];
  f.read(magic, 8);
  if (std::memcmp(magic, "\x93NUMPY", 6) != 0) { err = "not a .npy file"; return false; }
  uint32_t hl = 0;
  if (magic[6] == 1) { uint16_t h; f.read(reinterpret_cast<char*>(&h), 2); hl = h; }
  else f.read(reinterpret_cast<char*>(&hl), 4);
  std::string hdr(hl, ' ');
  f.read(&hdr[0], hl);
  if (hdr.find("'|u1'") == std::string::npos) { err = "xor table must be uint8"; return false; }
  out.assign(std::istreambuf_iterator<char>(f), std::istreambuf_iterator<char>());
  if (out.size() != 4096) { err = "xor table must have 4096 entries"; return false; }
  return true;
}

extern "C" {

hdz_live* hdz_live_create(double carrier_hz, const char* replay_path, const char* xor_npy_path, int repair, int guide,
                          char** error) {
  std::string err;
  std::vector<uint8_t> x;
  if (!load_npy_u8(xor_npy_path, x, err)) { if (error) *error = dup(err); return nullptr; }
  hdz::Params p;
  if (repair == 0) { p.NS = 0; p.NP = 0; p.IT = 0; }
  else if (repair == 2) { p.NS = 40; p.NP = 8; p.IT = 3; }
  p.guide = guide != 0;
  auto* h = new hdz_live;
  h->dec.reset(new hdz::Decoder(carrier_hz, replay_path, x, p));
  if (!h->dec->error().empty()) {
    if (error) *error = dup(h->dec->error());
    delete h;
    return nullptr;
  }
  return h;
}

int hdz_live_process(hdz_live* d, const float* iq, size_t n, double fs, double fc, const unsigned char** rgb,
                     const unsigned char** luma, const char** meta_json) {
  int r;
  try {
    r = d->dec->process(reinterpret_cast<const std::complex<float>*>(iq), n, fs, fc, d->pic);
  } catch (const std::exception& e) {
    d->meta = std::string("{\"error\": \"") + e.what() + "\"}";
    if (meta_json) *meta_json = d->meta.c_str();
    return -1;
  }
  if (r < 0) {
    d->meta = "{\"error\": \"" + d->dec->error() + "\"}";
    if (meta_json) *meta_json = d->meta.c_str();
    return -1;
  }
  if (r == 0) return 0;
  const auto& P = d->pic;
  std::ostringstream m;
  m << "{\"standard\": \"HDZero\", \"vsync\": true, \"backend\": \"C++ (ours) + Kepyur pixels\""
    << ", \"guided\": " << (P.guided ? "true" : "false") << ", \"units_repaired\": " << P.units_repaired
    << ", \"units_concealed\": " << P.units_concealed << ", \"units_unreliable\": " << P.units_unreliable
    << ", \"frame_copies\": " << P.frame_copies << ", \"sign_err\": " << std::round(P.sign_err * 1000) / 1000
    << ", \"offset_hz\": " << long(P.offset_hz)
    << ", \"t_front_s\": " << P.t_front_s << ", \"t_total_s\": " << P.t_total_s << "}";
  d->meta = m.str();
  if (rgb) *rgb = P.rgb.data();
  if (luma) *luma = P.luma.data();
  if (meta_json) *meta_json = d->meta.c_str();
  return 1;
}

void hdz_live_reset(hdz_live* d) { d->dec->reset_history(); }
void hdz_live_destroy(hdz_live* d) { delete d; }
void hdz_live_free(char* p) { std::free(p); }

}  // extern "C"
