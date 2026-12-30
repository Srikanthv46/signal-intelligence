// HDZero bench (live decoder, C++): pixels from the oracle program, kept running.
// The pixel stage is Kepyur's hdz_replay (GPL-2.0), run as SEPARATE PROCESSES (`hdz_replay --serve`, a local patch of
// the oracle tool: uint32 n, n x 334180 cell bytes in; n RGBX frames out). Nothing of it is linked or included here.
// Interim until our own pixel stage exists (user decision 2026-12-18).
#pragma once
#include <cstdint>
#include <memory>
#include <string>
#include <vector>

namespace hdz {

// one hdz_replay --serve process
class Server {
 public:
  explicit Server(const std::string& path);
  ~Server();
  bool ok() const { return pid_ > 0; }
  const std::string& error() const { return err_; }
  // M units -> M x 384 pixels, packed 5390 to a frame; one round trip
  bool draw(const uint8_t* units, size_t M, uint8_t* px);
 private:
  bool restart();
  void stop();
  std::string path_, err_;
  int pid_ = -1, to_ = -1, from_ = -1;
  std::vector<uint8_t> inbuf_, frame_;
};

// distinct units -> pixel slots (open addressing over 62-byte keys stored in place)
class UnitTable {
 public:
  void reset(size_t cap);                        // room for cap entries
  size_t size() const { return n_; }
  size_t cap() const { return cap_; }
  // index of key, or -1
  int64_t find(const uint8_t* key, uint64_t h) const;
  // insert (key not present); returns its index
  size_t insert(const uint8_t* key, uint64_t h);
  uint8_t* px(size_t i) { return &px_[i * 384]; }
  const uint8_t* key(size_t i) const { return &keys_[i * 62]; }
 private:
  size_t cap_ = 0, n_ = 0, mask_ = 0;
  std::vector<uint32_t> slot_;                   // 0 empty, else index + 1
  std::vector<uint8_t> keys_, px_;
};

class Renderer {
 public:
  explicit Renderer(const std::string& replay_path);
  ~Renderer();
  Renderer(const Renderer&) = delete;
  Renderer& operator=(const Renderer&) = delete;
  bool ok() const;
  const std::string& error() const { return err_; }
  // M units (M x 62 cells) -> pixels M x (8 x 16 x 3) uint8. A unit's pixels depend only on its 62 cells (measured
  // 2026-12-18) and the oracle is deterministic, so each distinct unit is drawn once: repeats in the batch and units
  // drawn recently (two generations of up to $HDZ_CACHE units, default 200000, ~90 MB each) are copied. The units
  // still to draw are split over $HDZ_SERVERS oracle processes (default 2) drawing at the same time.
  bool render_units(const uint8_t* units, size_t M, std::vector<uint8_t>& px);
  struct Stats { size_t asked = 0, drawn = 0; double t_all = 0, t_draw = 0; } stats;

 private:
  std::vector<std::unique_ptr<Server>> srv_;
  std::string err_;
  UnitTable gen_[2], fresh_;                     // gen_[0] newest
  size_t cap_ = 200000;
  std::vector<uint8_t> todo_;
};

}  // namespace hdz
