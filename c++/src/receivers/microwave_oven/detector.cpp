// Microwave-oven detector (python: receivers/microwave_oven/detector.py). dtypes as numpy: the log power, the
// per-bin median and the excess are float32; the 4-frame cumulative sum and everything after it are float64;
// the scalars are Python floats.
#include "receivers/microwave_oven/detector.hpp"

#include <algorithm>
#include <cmath>

#include "core/fft.hpp"
#include "core/npcompat.hpp"
#include "core/parallel.hpp"

namespace si::rx::microwave_oven {

namespace {

struct Grid {
  dmat Es;                                 // smoothed excess (dB): 4 frames x 3 bins, Ts x Fs (row stride F)
  dvec fr;                                 // bin frequencies (Hz), Fs
  size_t Fs = 0;
};

bool grid(const Spectrogram& S, double fs, double fc, Grid& out) {
  std::vector<size_t> keep;
  for (size_t j = 0; j < S.f.size(); ++j)
    if (std::fabs(S.f[j] - fc) < kInner * fs && S.f[j] >= kBandLo && S.f[j] <= kBandHi) keep.push_back(j);
  const size_t T = S.P.rows, F = keep.size();
  if (F < kMinBins || T < 8) return false;
  // L = 10 * log10(P[:, keep] + float32(1e-20)) in float32
  fmat L(T, F);
  parallel_for(T, [&](size_t r) {
    const float* p = S.P.row(r);
    float* l = L.row(r);
    for (size_t j = 0; j < F; ++j) l[j] = 10.0f * std::log10(p[keep[j]] + 1e-20f);
  });
  // median over every 4th frame, per bin (float32)
  const size_t T4 = (T + 3) / 4;
  fvec M(F);
  parallel_for(F, [&](size_t j) {
    fvec col(T4);
    for (size_t r = 0, k = 0; r < T; r += 4, ++k) col[k] = L(r, j);
    M[j] = np::median_inplace(col.data(), T4);
  });
  // E = L - M (float32); 4-frame mean via a float64 cumulative sum over frames; then the 3-bin mean in place
  const size_t Ts = T - 3, Fs = F - 2;
  out.Es = dmat(Ts, F);
  dmat& Es = out.Es;
  parallel_for(F, [&](size_t j) {
    dvec c(T + 1, 0.0);
    for (size_t r = 0; r < T; ++r) c[r + 1] = c[r] + static_cast<double>(L(r, j) - M[j]);
    for (size_t r = 0; r < Ts; ++r) Es(r, j) = (c[r + 4] - c[r]) / 4;
  });
  parallel_for(Ts, [&](size_t r) {
    double* e = Es.row(r);
    for (size_t j = 0; j < Fs; ++j) e[j] = (e[j] + e[j + 1] + e[j + 2]) / 3;
  });
  out.Fs = Fs;
  out.fr.resize(Fs);
  for (size_t j = 0; j < Fs; ++j) out.fr[j] = S.f[keep[j + 1]];
  return true;
}

using Peaks = std::vector<std::pair<long, std::vector<long>>>;   // (frame, bins), frames ascending

// python _peaks / _contrast: per frame every local maximum of the excess >= kRidgeDb that stands out from its
// sides by >= kContrastDb (excess minus the higher of the mean excess d0..d1 bins left and right, a side outside
// the band ignored, at most the excess), highest contrast first, >= d1 bins apart, at most kMaxPeaks
Peaks peaks_of(const Grid& G, long d0, long d1) {
  const size_t Ts = G.Es.rows;
  const long nb = static_cast<long>(G.Fs);
  std::vector<std::vector<std::pair<long, double>>> per(Ts);
  parallel_for(Ts, [&](size_t i) {
    const double* e = G.Es.row(i);
    dvec cs;
    for (long j = 1; j < nb - 1; ++j) {
      if (!(e[j] >= kRidgeDb && e[j] >= e[j - 1] && e[j] > e[j + 1])) continue;
      if (cs.empty()) {                    // row cumulative sum with a leading 0 (np.cumsum: sequential)
        cs.assign(static_cast<size_t>(nb) + 1, 0.0);
        for (long k = 0; k < nb; ++k) cs[k + 1] = cs[k] + e[k];
      }
      const long lo0 = std::max(j - d1, 0L), lo1 = std::max(j - d0 + 1, 0L);
      const long hi0 = std::min(j + d0, nb), hi1 = std::min(j + d1 + 1, nb);
      const long nl = lo1 - lo0, nr = hi1 - hi0;
      const double ml = nl > 0 ? (cs[lo1] - cs[lo0]) / static_cast<double>(nl) : -INFINITY;
      const double mr = nr > 0 ? (cs[hi1] - cs[hi0]) / static_cast<double>(nr) : -INFINITY;
      const double cv = std::min(e[j] - std::max(ml, mr), e[j]);
      if (cv >= kContrastDb) per[i].emplace_back(j, cv);
    }
  });
  Peaks out;
  for (size_t i = 0; i < Ts; ++i) {
    auto& c = per[i];
    if (c.empty()) continue;
    std::vector<long> kept;
    if (c.size() == 1) {
      kept.push_back(c[0].first);
    } else {
      std::stable_sort(c.begin(), c.end(), [](const auto& x, const auto& y) {
        if (x.second != y.second) return x.second > y.second;
        return x.first < y.first;
      });
      for (const auto& [b, v] : c) {
        bool far = true;
        for (long q : kept) far = far && std::labs(b - q) >= d1;
        if (far) {
          kept.push_back(b);
          if (kept.size() == kMaxPeaks) break;
        }
      }
    }
    out.emplace_back(static_cast<long>(i), std::move(kept));
  }
  return out;
}

struct Track {
  std::vector<long> frames, bins;
};

// python _tracks: a peak continues the nearest active track < kStepHz away whose last peak is <= kGapS earlier
// (ties: the older track), else starts a new one
std::vector<Track> tracks_of(const Peaks& P, const dvec& fr, double dt) {
  const long maxgap = static_cast<long>(kGapS / dt);
  std::vector<Track> tracks;
  std::vector<size_t> active;
  for (const auto& [i, bins] : P) {
    std::vector<size_t> keep;
    for (size_t t : active)
      if (i - tracks[t].frames.back() <= maxgap) keep.push_back(t);
    active.swap(keep);
    std::vector<size_t> used;
    for (long b : bins) {
      long best = -1;
      double bd = kStepHz;
      for (size_t t : active) {
        if (std::find(used.begin(), used.end(), t) != used.end()) continue;
        const double df = std::fabs(fr[b] - fr[tracks[t].bins.back()]);
        if (df < bd) {
          best = static_cast<long>(t);
          bd = df;
        }
      }
      if (best < 0) {
        tracks.push_back({{i}, {b}});
        active.push_back(tracks.size() - 1);
        used.push_back(tracks.size() - 1);
      } else {
        tracks[best].frames.push_back(i);
        tracks[best].bins.push_back(b);
        used.push_back(static_cast<size_t>(best));
      }
    }
  }
  return tracks;
}

// running median over 2 * kTrackHalf + 1 values, the window truncated at the ends (np.median per window)
dvec track_of(const dvec& v) {
  const long n = static_cast<long>(v.size()), h = static_cast<long>(kTrackHalf);
  dvec out(n);
  dvec buf;
  for (long i = 0; i < n; ++i) {
    const long lo = std::max(0L, i - h), hi = std::min(n, i + h + 1);
    out[i] = np::median_buf(v.data() + lo, static_cast<size_t>(hi - lo), buf);
  }
  return out;
}

void shape_of(const dvec& tr, std::string& shape, double& pos) {
  const size_t k = np::argmax(tr);
  pos = static_cast<double>(k) / static_cast<double>(std::max<size_t>(1, tr.size() - 1));
  const double rise = tr[k] - tr.front(), fall = tr[k] - tr.back();
  if (rise >= 0.5e6 && fall >= 0.5e6) shape = "rise-fall";
  else if (rise >= 0.5e6) shape = "rising";
  else if (fall >= 0.5e6) shape = "falling";
  else shape = "flat";
}

struct Piece {
  long a, b, ta, tb;                       // extended burst and carrier track (smoothed frames)
  dvec track, lv;
  double lo, hi;
};

dvec spacings(const std::vector<Burst>& B) {
  dvec out;
  for (size_t i = 0; i + 1 < B.size(); ++i) {
    const Burst &p = B[i], &q = B[i + 1];
    // from where the carrier starts (ends): the noisy edges cannot be told from a strong neighbour's spill
    if (!p.cut_start && !q.cut_start) out.push_back(q.c0 - p.c0);
    else if (!p.cut_end && !q.cut_end) out.push_back(q.c1 - p.c1);
  }
  return out;
}

// python mains_of: the mains frequencies whose period (or a multiple) is within kMainsTolS of the spacing
std::vector<double> mains_of(double sp) {
  static const double kMains[2][2] = {{50.0, 20e-3}, {60.0, 1.0 / 60}};
  std::vector<double> out;
  for (const auto& m : kMains) {
    const int64_t k = std::max<int64_t>(1, py_round_int(sp / m[1]));
    if (std::fabs(sp - static_cast<double>(k) * m[1]) <= kMainsTolS) out.push_back(m[0]);
  }
  return out;
}

}  // namespace

Spectrogram stft_power(const cfvec& x, double fs, double fc, size_t nfft) {
  Spectrogram S;
  S.nfft = S.hop = nfft;
  S.fs = fs;
  S.fc = fc;
  const size_t T = x.size() / nfft;
  fvec w(nfft);
  for (size_t n = 0; n < nfft; ++n)
    w[n] = static_cast<float>(nfft > 1 ? 0.5 - 0.5 * std::cos(2.0 * kPi * static_cast<double>(n) / (nfft - 1.0)) : 1.0);
  fvec w2(nfft);
  for (size_t n = 0; n < nfft; ++n) w2[n] = w[n] * w[n];
  const float wsum = np::sum(w2.data(), w2.size());
  cfmat Fm(T, nfft);
  for (size_t r = 0; r < T; ++r)
    for (size_t n = 0; n < nfft; ++n) Fm(r, n) = x[r * nfft + n] * w[n];
  fft::fft_rows(Fm, true);
  S.P = fmat(T, nfft);
  const size_t h = nfft / 2;
  for (size_t r = 0; r < T; ++r)
    for (size_t k = 0; k < nfft; ++k) {
      const float a = np::cabs(Fm(r, k));
      S.P(r, (k + h) % nfft) = a * a / wsum;
    }
  S.f.resize(nfft);
  for (size_t k = 0; k < nfft; ++k)
    S.f[k] = fc + (static_cast<double>(k) - static_cast<double>(nfft / 2)) * fs / static_cast<double>(nfft);
  S.t.resize(T);
  for (size_t r = 0; r < T; ++r) S.t[r] = static_cast<double>(r * nfft) / fs;
  return S;
}

std::vector<Burst> measure(const Spectrogram& spec, double fs, double fc) {
  Grid G;
  if (!grid(spec, fs, fc, G)) return {};
  const double dt = spec.dt();
  const long n = static_cast<long>(G.Es.rows);
  const dvec& fr = G.fr;
  const double df = fr[1] - fr[0];
  const auto tracks = tracks_of(peaks_of(G, static_cast<long>(py_round_int(kPeakInHz / df)),
                                         static_cast<long>(py_round_int(kPeakSepHz / df))), fr, dt);
  const long ext_max = static_cast<long>(kExtMaxS / dt);
  std::vector<Piece> pieces;
  for (const auto& T : tracks) {
    const long a = T.frames.front(), b = T.frames.back();
    const double dur = static_cast<double>(b - a + 1) * dt;
    if (!(kRunMinS <= dur && dur <= kRunMaxS)) continue;
    if (static_cast<double>(T.frames.size()) < kRunFill * static_cast<double>(b - a + 1)) continue;
    dvec ff, lvv;
    for (size_t k = 0; k < T.frames.size(); ++k) {
      ff.push_back(fr[T.bins[k]]);
      lvv.push_back(G.Es(T.frames[k], T.bins[k]));
    }
    const dvec tr = track_of(ff);
    const double span = *std::max_element(tr.begin(), tr.end()) - *std::min_element(tr.begin(), tr.end());
    if (!(kSpanMinHz <= span && span <= kSpanMaxHz)) continue;
    // extension: excess >= kExtDb within kExtHz of where the track starts (ends), whatever is elsewhere
    auto ok = [&](long i, double f0) {
      const double* e = G.Es.row(i);
      double m = -INFINITY;
      for (size_t j = 0; j < G.Fs; ++j)
        if (std::fabs(fr[j] - f0) <= kExtHz) m = std::max(m, e[j]);
      return m >= kExtDb;
    };
    long a0 = a, miss = 0;
    while (a0 > 0 && miss <= kExtMiss && a - a0 < ext_max) {
      --a0;
      miss = ok(a0, tr.front()) ? 0 : miss + 1;
    }
    a0 += miss;
    long b0 = b;
    miss = 0;
    while (b0 < n - 1 && miss <= kExtMiss && b0 - b < ext_max) {
      ++b0;
      miss = ok(b0, tr.back()) ? 0 : miss + 1;
    }
    b0 -= miss;
    const double fmin = *std::min_element(ff.begin(), ff.end()), fmax = *std::max_element(ff.begin(), ff.end());
    pieces.push_back({a0, b0, a, b, tr, lvv, fmin, fmax});
  }
  std::stable_sort(pieces.begin(), pieces.end(), [](const Piece& x, const Piece& y) {
    if (x.a != y.a) return x.a < y.a;
    return x.lo < y.lo;
  });
  std::vector<Piece> merged;
  for (auto& p : pieces) {
    if (!merged.empty()) {
      Piece& q = merged.back();
      if (static_cast<double>(p.a - q.b) * dt <= kMergeGapS && p.lo - kExtHz <= q.hi && p.hi + kExtHz >= q.lo) {
        q.b = std::max(q.b, p.b);
        q.tb = std::max(q.tb, p.tb);
        q.track.insert(q.track.end(), p.track.begin(), p.track.end());
        q.lv.insert(q.lv.end(), p.lv.begin(), p.lv.end());
        q.lo = std::min(q.lo, p.lo);
        q.hi = std::max(q.hi, p.hi);
        continue;
      }
    }
    merged.push_back(p);
  }
  std::vector<Burst> out;
  for (auto& p : merged) {
    Burst bu;
    bu.a = p.a;
    bu.b = p.b;
    bu.t0 = static_cast<double>(p.a) * dt;
    bu.t1 = static_cast<double>(p.b + 4) * dt;           // smoothed frame i spans frames i..i+3
    bu.c0 = static_cast<double>(p.ta) * dt;
    bu.c1 = static_cast<double>(p.tb) * dt;
    bu.cut_start = p.a <= kExtMiss + 1;
    bu.cut_end = p.b >= n - 2 - kExtMiss;
    const double on_s = bu.t1 - bu.t0;
    const bool cut = bu.cut_start || bu.cut_end;
    if (!cut && !(kOnMinS <= on_s && on_s <= kOnMaxS)) continue;
    if (cut && !(kEdgeMinS <= on_s && on_s <= kOnMaxS)) continue;
    shape_of(p.track, bu.shape, bu.peak_pos);
    bu.f_lo = *std::min_element(p.track.begin(), p.track.end());
    bu.f_hi = *std::max_element(p.track.begin(), p.track.end());
    bu.span = bu.f_hi - bu.f_lo;
    bu.level_db = np::median(p.lv);
    bu.track = std::move(p.track);
    out.push_back(std::move(bu));
  }
  // two tracks overlapping in time are one emitter per block: keep the stronger
  std::stable_sort(out.begin(), out.end(), [](const Burst& x, const Burst& y) { return x.t0 < y.t0; });
  std::vector<Burst> kept;
  for (auto& u : out) {
    if (!kept.empty() && u.t0 < kept.back().t1) {
      if (u.level_db > kept.back().level_db) kept.back() = std::move(u);
      continue;
    }
    kept.push_back(std::move(u));
  }
  return kept;
}

std::vector<Emission> detect(const Spectrogram& spec, double fs, double fc) {
  const auto bursts = measure(spec, fs, fc);
  if (bursts.empty()) return {};
  const dvec sp = spacings(bursts);
  std::vector<std::vector<double>> fits;
  for (double s : sp) fits.push_back(mains_of(s));
  Json cand = Json::array();
  std::vector<double> cand_v;
  for (double hz : {50.0, 60.0}) {
    bool all = !sp.empty();
    for (const auto& f : fits) all = all && std::find(f.begin(), f.end(), hz) != f.end();
    if (all) {
      cand.push_back(hz);
      cand_v.push_back(hz);
    }
  }
  bool periodic = !sp.empty();
  for (const auto& f : fits) periodic = periodic && !f.empty();
  const Json mains = cand_v.size() == 1 ? Json(cand_v[0]) : Json(nullptr);
  const double conf = periodic ? kConfPeriodic : kConfSingle;
  Json spj = Json::array();
  for (double s : sp) spj.push_back(py_round(s * 1e3, 2));
  std::vector<Emission> out;
  for (const auto& bu : bursts) {
    const dvec& tr = bu.track;
    const auto lin = np::linspace(0.0, static_cast<double>(tr.size() - 1), std::min<size_t>(9, tr.size()));
    Json trj = Json::array();
    for (double v : lin) trj.push_back(py_round(tr[static_cast<size_t>(np::round(v, 0))] / 1e6, 2));
    Json F = Json::object();
    F["modulation"] = "unmodulated (magnetron)";
    F["on_ms"] = py_round(bu.t1 * 1e3 - bu.t0 * 1e3, 2);
    F["cut_by_block_edge"] = bu.cut_start || bu.cut_end;
    F["track_low_mhz"] = py_round(bu.f_lo / 1e6, 2);
    F["track_high_mhz"] = py_round(bu.f_hi / 1e6, 2);
    F["track_span_mhz"] = py_round(bu.span / 1e6, 2);
    F["shape"] = bu.shape;
    F["peak_position"] = py_round(bu.peak_pos, 2);
    F["ridge_db"] = py_round(bu.level_db, 1);
    F["track_mhz"] = trj;
    F["spacings_ms"] = spj;
    F["mains_gated"] = periodic;
    F["mains_hz"] = mains;
    F["mains_hz_candidates"] = cand;
    const double lo = bu.f_lo - 1e6, hi = bu.f_hi + 1e6;
    Emission e;
    e.family = "microwave_oven";
    e.label = "microwave_oven";
    e.start_us = bu.t0 * 1e6;
    e.end_us = bu.t1 * 1e6;
    e.f_lo_mhz = lo / 1e6;
    e.f_hi_mhz = hi / 1e6;
    e.center_mhz = (lo + hi) / 2e6;
    e.snr_db = py_round(bu.level_db, 1);
    e.confidence = conf;
    e.features = std::move(F);
    out.push_back(std::move(e));
  }
  return out;
}

std::vector<Emission> detect(const cfvec& x, double fs, double fc) { return detect(stft_power(x, fs, fc), fs, fc); }

}  // namespace si::rx::microwave_oven
