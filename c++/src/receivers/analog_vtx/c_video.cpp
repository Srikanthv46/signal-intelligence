// C API of the streaming FieldDemodulator (include/spectrum_intel/c_video.h), built only into libsi_video
// (-DSI_VIDEO_LIB=ON): viewers in other languages get the C++ demodulator without the pipeline.
#include <spectrum_intel/c_video.h>

#include <cstdint>
#include <cstdlib>
#include <cstring>
#include <optional>
#include <string>

#include "receivers/analog_vtx/video.hpp"

struct si_video {
  si::rx::analog_vtx::FieldDemodulator demod;
  std::optional<si::rx::analog_vtx::VideoFrame> last;
  std::string meta;
  si::cfvec buf;
  explicit si_video(si::rx::analog_vtx::FieldDemodulator d) : demod(std::move(d)) {}
};

namespace {
char* dup(const std::string& s) {
  char* p = static_cast<char*>(std::malloc(s.size() + 1));
  if (p) std::memcpy(p, s.c_str(), s.size() + 1);
  return p;
}
}  // namespace

extern "C" {

si_video* si_video_create(const char* fields_json, int color, char** error) {
  try {
    const si::Json f = si::Json::parse(fields_json ? fields_json : "{}");
    auto* v = new si_video(si::rx::analog_vtx::FieldDemodulator::from_fields(f));
    v->demod.set_color(color != 0);
    return v;
  } catch (const std::exception& e) {
    if (error) *error = dup(e.what());
    return nullptr;
  }
}

void si_video_destroy(si_video* v) { delete v; }

void si_video_set_color(si_video* v, int on) {
  if (v) v->demod.set_color(on != 0);
}

int si_video_process(si_video* v, const void* iq, size_t n, int format, double fs, double fc, size_t* rows,
                     size_t* cols, const unsigned char** gray, const unsigned char** rgb, const char** meta_json) {
  if (rows) *rows = 0;
  if (cols) *cols = 0;
  if (gray) *gray = nullptr;
  if (rgb) *rgb = nullptr;
  if (meta_json) *meta_json = nullptr;
  if (!v) return -1;
  try {
    v->buf.resize(n);
    if (format == SI_VIDEO_CI16) {
      const int16_t* s = static_cast<const int16_t*>(iq);
      for (size_t i = 0; i < n; ++i) v->buf[i] = si::cf(static_cast<float>(s[2 * i]), static_cast<float>(s[2 * i + 1]));
    } else {
      std::memcpy(v->buf.data(), iq, n * sizeof(si::cf));
    }
    v->last = v->demod.process(v->buf, fs, fc);
    if (!v->last) return 0;
    v->meta = v->last->meta.dump();
    if (rows) *rows = v->last->rows;
    if (cols) *cols = v->last->cols;
    if (gray) *gray = v->last->image.data();
    if (rgb) *rgb = v->last->rgb.empty() ? nullptr : v->last->rgb.data();
    if (meta_json) *meta_json = v->meta.c_str();
    return 1;
  } catch (const std::exception& e) {
    v->meta = si::Json{{"error", e.what()}}.dump();
    if (meta_json) *meta_json = v->meta.c_str();
    return -1;
  }
}

void si_video_free(char* p) { std::free(p); }

}  // extern "C"
