// Analog FM video (PAL / NTSC composite) -> a picture, one full frame (both fields) per block
// (python: receivers/analog_vtx/video.py, FieldDemodulator / VideoFrame).
//
// A streaming demodulator for a VTX that detect() already found: build it from the
// detection, then feed it consecutive (or non-contiguous) IQ blocks; every block that holds
// a vertical sync gives one frame [2 x lines, 720]: luma, and colour (rgb) when the VTX sends a
// colour burst.
//
//   auto demod = FieldDemodulator::from_fields(signal["decoded"]["fields"]);   // report fields
//   auto demod = FieldDemodulator::from_emission(e);                           // detect() output
//   if (auto fr = demod.process(iq, fs, fc)) use(fr->image, fr->rows, fr->cols, fr->meta);
//
// Same steps as Python:
//  - slice (the VTX's own band + 1.5 MHz) + power-weighted FM discriminator, 31-tap low-pass;
//    band guard: a strong neighbour at a band edge (measured in the frames where the VTX sits at
//    its other extreme) narrows that side of the slice, if 3 dB over the M2M4 noise floor or over the core;
//  - the line clock as an H-PLL over the block (sync phase from the fold at the detector's rate,
//    every line's sync edge placed by the 4.7 us box and timed by a short step filter, robust
//    straight-line fit, weighted against the detector's rate; below the FM threshold the phase from the
//    block's folded sync trailing edge minus the width a clean block measured, sync_rise, checked against
//    a blanking template (sync, porch, picture; blank_fit) that a sync pulled up to the porch cannot fool;
//    an equalised weak block timed on the slice before the equaliser, its field sync too if none found);
//  - interference tones (a drone's DC-DC ripple on the video): found in the block spectrum,
//    confirmed and fitted on the blanking per 2 ms window, refined from all samples per 0.25 ms,
//    harmonics by synchronous averaging (strong ones tracked), the model subtracted;
//  - interference bursts (Wi-Fi on the channel, slice power 10 dB over its median) refilled from 4 (PAL) / 2 (NTSC)
//    lines earlier, their lines taken from the other field; the block's slices from 4 polyphase FFTs in parallel;
//  - raster of every line; field-sync runs (broad pulses, in half-lines; by level on a weak VTX; refined by +-1
//    half-line and matched by the whole field-sync pattern, vbi_refine / vbi_match) give the field parity
//    and every field instance in the block; the frame: the primary field on its rows, the
//    adjacent one woven in (motion-adaptive), missing rows interpolated;
//  - levels (medians over every line) from the sync depth as a TV (the picture's white when the sync is
//    compressed; below the threshold the picture's own span when wider, white at the 95th percentile when
//    compressed); sync-tip noise; above NOISY the luma low-passed to 3.5 MHz and 3x3-median filtered (5x5
//    above 0.3); rows a long burst took from both fields held from the last frame.
// Colour (python FieldDemodulator.chroma): the plain discriminator low-passed to 5.8 MHz (95 taps)
// on a 1024-per-line grid, the tone model removed, mixed with the line-locked subcarrier, 95-tap
// 1 MHz chroma filter, burst gate tried at three offsets, burst phase averaged over same-parity
// lines (PAL: two-line reference, V switch, delay line), sync-depth levels and burst ACC, luma from
// the weighted discriminator (its chroma removed), half-width 3x3 median on U and V, the frame
// woven as the luma, field-level and noise colour killers, soft colour killer (U, V x the burst's Wiener gain). FIR filters are direct convolutions in
// float64 where scipy uses oaconvolve; least squares by SVD; outputs agree to rounding.
#pragma once

#include <memory>
#include <optional>
#include <string>
#include <vector>

#include "core/dsp.hpp"
#include "core/model.hpp"
#include "core/types.hpp"

namespace si::rx::analog_vtx {

constexpr int kVideoWidth = 720;

// python STANDARDS: active-video start after the sync edge and its length (us), back-porch window
// (us), active lines per field, nominal line rate, lines per frame, first active line of field 1
// after the first line of its field-sync run, broad-pulse half-lines per field sync
struct VideoStandard {
  double active_us0, active_len_us, porch_us0, porch_us1;
  int lines;
  double fl;
  int frame, first, broad;
};
const VideoStandard& video_standard(const std::string& std_name);   // "pal" | "ntsc"

struct VideoFrame {
  size_t rows = 0, cols = 0;
  std::vector<uint8_t> image;   // row-major, 0 = black (luma, chroma included)
  std::vector<uint8_t> rgb;     // row-major [rows, cols, 3]; empty: no colour burst (or color off)
  Json meta = Json::object();   // line_rate_hz, line_rate_ppm, vsync, lines, noise, denoise, field,
                                // progressive, tones_hz, sync_compressed, dropout_lines, sync_jitter_us, standard,
                                // picture_score (noisy), held_frame (no picture),
                                // center_mhz, band_mhz, color, color_killer, burst_ratio,
                                // burst_field, burst_gate_us, burst_swing, eq_db, equalized
  std::shared_ptr<Image> to_image() const;
};

class FieldDemodulator {
 public:
  FieldDemodulator(double center_hz, double line_rate_hz, const std::string& standard = "ntsc",
                   std::optional<double> sync_hz = std::nullopt, std::optional<double> bw_hz = std::nullopt,
                   const std::string& polarity = "sync_low", bool color = true);
  static FieldDemodulator from_fields(const Json& fields);     // report decoded.fields (analog_vtx plugin)
  static FieldDemodulator from_emission(const Emission& e);    // detect() output

  bool in_band(double fs, double fc) const;
  // one block -> one frame (both fields), or nullopt (out of band, too short, no picture). ch: an
  // existing Channelizer of this block (optional).
  std::optional<VideoFrame> process(const cfvec& iq, double fs, double fc, const Channelizer* ch = nullptr);
  // a frame with no picture (meta picture_score below NO_PICTURE): the last frame held (meta held_frame), else calmed
  void no_picture(VideoFrame& fr);

  // the stages, public for tests. raster: d = the weighted discriminator low-passed to 4.8 MHz,
  // dw = the same before the low-pass (the tones' harmonics are fitted on it), or nullptr; yk = the slice before the
  // equaliser (d is equalised: a weak block's line clock), or nullptr.
  std::optional<VideoFrame> raster(const fvec& d, double ofs, const fvec* dw = nullptr, const cfvec* yk = nullptr);
  // colour of the frame raster() just mapped, from the plain discriminator low-passed to 5.8 MHz
  // (dw: the weighted one, same filter, for the luma): fills fr.rgb (or leaves it empty) and meta
  // check_noise: the chroma comes from another slice than the luma (NTSC, equalised): kill on its own noise
  void chroma(const fvec& d, double ofs, VideoFrame& fr, const fvec* dw = nullptr, bool check_noise = false) const;
  // band edges (Hz from the VTX centre) clear of a strong neighbour (python _guard_edges)
  // hit: interference-burst samples of y (left out), or nullptr
  std::pair<double, double> guard_edges(const cfvec& y, double ofs, double hb,
                                        const std::vector<uint8_t>* hit = nullptr) const;

  bool color() const { return color_; }
  void set_color(bool on) { color_ = on; }

  const std::string& standard() const { return std_; }
  double rate() const { return rate_; }
  double center_hz() const { return center_hz_; }

  // which block line goes on which frame row (python _frame_map)
  struct FrameMap {
    std::vector<int64_t> pri, sec, pri_rows, sec_rows;   // block line per field row (-1: none), frame rows
    int field = 0;
    bool prog = false, vsync = false;
  };

 private:
  std::string std_;
  VideoStandard p_;
  double center_hz_, sync_hz_, own_hb_, half_bw_, rate0_, rate_, polarity_;
  bool color_ = true;
  std::optional<bool> progressive_;   // learnt from blocks with two field syncs
  mutable bool color_on_ = false;     // the colour killer's state (hysteresis between blocks)
  std::vector<uint8_t> dropout_;      // per line of the last block: the signal dropped out
  std::vector<uint8_t> hit_;          // per discriminator sample of the block: interference burst (empty: none)
  std::optional<std::pair<double, double>> clk_;   // (t0, T) of the last block
  double sync_w_ = 0;                              // line start to sync trailing edge (s), learnt on clean blocks
  double pic_w_ = 0;                               // line start to the picture (s), learnt on clean blocks
  std::vector<uint8_t> hold_;                      // frame rows no field fills (long burst; empty: none)
  std::vector<uint8_t> last_img_, last_rgb_;       // the last frame: those rows are held from it
  int held_ = 0;                                   // blocks in a row shown as the last frame (no picture)
  struct Timing {
    double t0, T, sync, black, white;
    FrameMap fmap;
    double noise;                  // sync-tip noise / (white - black)
    int med;                       // the noisy-luma median size (0: none)
  };
  std::optional<Timing> timing_;   // set by raster(), used by chroma()
  struct EdgeFit {
    double t0, T, se, jitter_us;
  };
  // interference tones of the last block
  struct Track {
    double f;
    dvec tc;
    std::vector<std::complex<double>> A;
  };
  struct Phasor {
    cfvec z;    // unit phasor of the tracked phase
    fvec a;     // amplitude |A(t)|
  };
  struct Coef {
    std::complex<double> c{0, 0};   // constant (scaled with |A(t)| / its mean)
    cfvec arr;                      // or tracked per sample
    bool nonzero() const { return !arr.empty() || c != std::complex<double>(0, 0); }
  };
  struct Harm {
    double f;
    std::vector<Coef> cs;   // harmonics 2, 3, ...
  };
  std::vector<Track> tracks_;
  std::vector<Phasor> e1_;
  std::vector<Harm> harm_;
  bool have_harm_ = false;

  std::optional<EdgeFit> edge_fit(const fvec& d, double ofs, double t0, double T) const;
  void prior_blend(double& t0, double& T, double se, double dur, double jit_us) const;
  fvec conceal(const fvec& x, double ofs) const;   // python _conceal
  std::vector<uint8_t> hit_lines(double ofs, double t0, double T, int64_t n_lines) const;   // empty: no burst
  double sync_noise(const fvec& d, double ofs, double t0, double T, int64_t n_lines) const;
  dvec cancel_tones(const fvec& d, double ofs, double t0, double T);
  void track_phasors(size_t n, double ofs);
  void refine_tracks(const fvec& d, double ofs);
  std::vector<Harm> harmonics(const fvec& x, double ofs, double f_max) const;
  fvec tone_synth(double ofs, const std::vector<Harm>& harm, int fir_taps = 0, double fir_cut = 0) const;
  std::vector<std::pair<int64_t, int>> vbi_runs(const fvec& d, double ofs, double t0, double T, int64_t n_lines,
                                                double black, double sync);
  FrameMap frame_map(const std::vector<std::pair<int64_t, int>>& runs, int64_t n_lines, bool learn = true);
  static std::vector<std::pair<int64_t, int>> vbi_refine(const dvec& lv, const std::vector<std::pair<int64_t, int>>& runs,
                                                         int64_t Lh, const std::vector<uint8_t>& drop);
  static int64_t vbi_match(const dvec& lv, int64_t Lh, int64_t P);   // -1: none
  dmat noisy_luma(const dmat& A, int med) const;
  struct Rise {
    double t, gate;              // sync trailing edge after t0 (s), sync-tip noise / sync depth
    std::optional<double> pw;    // the step into the picture after t0 (s), if clear
  };
  std::optional<Rise> sync_rise(const fvec& d, double ofs, double t0, double T) const;
  static std::optional<double> blank_fit(const fvec& d, double ofs, double t0, double T, double sw, double pw);
  struct Clock {
    double t0 = 0, T = 0;
    std::optional<EdgeFit> tm;
    std::optional<Rise> rz;
  };
  Clock clock(const fvec& d, double ofs) const;
};

}  // namespace si::rx::analog_vtx
