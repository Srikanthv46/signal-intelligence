// HDZero bench (live decoder, C++): IQ block -> picture. Port of bench/hdzero_video/live.py HdzeroDecoder (v5:
// time-guided soft-decision unit repair of every frame copy). Our own code; the pixels come from the oracle program
// through render.hpp (separate process).
#pragma once
#include <complex>
#include <cstdint>
#include <deque>
#include <memory>
#include <string>
#include <vector>

#include "cells.hpp"
#include "front.hpp"
#include "render.hpp"

namespace hdz {

struct Params {
  int NS = 16, NP = 5, IT = 2;     // repair "fast"; full = 40, 8, 3; off = 0, 0, 0
  bool guide = true;               // time guidance from the recent pictures
  double T = 3.0, LAM = 0.3, SPREAD = 10.0, CPE = 0.3, CONC = 25.0, CONCR = 1.0;
  size_t NHIST = 4;
};

struct Picture {
  std::vector<uint8_t> rgb;        // 720 x 960 x 3
  std::vector<uint8_t> luma;       // 720 x 960
  int units_repaired = 0, units_concealed = 0, units_unreliable = 0, frame_copies = 0;
  bool guided = false;
  double offset_hz = 0, t_front_s = 0, t_total_s = 0;
  double sign_err = 0;             // mean sign-bit error probability per cell of the decoded frame
};

class Decoder {
 public:
  Decoder(double carrier_hz, const std::string& replay, const std::vector<uint8_t>& xor_table, Params p);
  // 1: a picture, 0: no picture in this block (link outside, no timing, no frame start), -1: error (see error()).
  int process(const std::complex<float>* x, size_t n, double fs, double fc, Picture& out);
  const std::string& error() const { return err_; }
  void reset_history() { hist_.clear(); }

 private:
  double carrier_;
  Params p_;
  std::vector<uint8_t> xor_;
  std::unique_ptr<Renderer> rend_;
  FrontWorkspace ws_;                      // front-end scratch, reused between blocks
  FrontResult fr_;
  std::deque<std::vector<float>> hist_;   // recent pictures as units (NU x 384), before concealment
  std::string err_;
};

}  // namespace hdz
