#include "render.hpp"

#include <climits>
#include <functional>

#include <algorithm>
#include <cerrno>
#include <chrono>
#include <csignal>
#include <cstdlib>
#include <cstring>
#include <spawn.h>
#include <sys/wait.h>
#include <thread>
#include <unistd.h>

#include "cells.hpp"

extern char** environ;

namespace hdz {

namespace {
constexpr int W = 960, H = 720;
constexpr size_t FRAME_BYTES = size_t(W) * H * 4;

struct Acc {
  double& d;
  std::chrono::steady_clock::time_point t = std::chrono::steady_clock::now();
  ~Acc() { d += std::chrono::duration<double, std::milli>(std::chrono::steady_clock::now() - t).count(); }
};

uint64_t hash62(const uint8_t* k) {
  uint64_t h = 0x9e3779b97f4a7c15ull;
  for (size_t i = 0; i < 56; i += 8) {
    uint64_t w; std::memcpy(&w, k + i, 8);
    h = (h ^ w) * 0xff51afd7ed558ccdull; h ^= h >> 32;
  }
  uint64_t w = 0; std::memcpy(&w, k + 56, 6);
  h = (h ^ w) * 0xc4ceb9fe1a85ec53ull; h ^= h >> 29;
  return h;
}

bool write_all(int fd, const uint8_t* p, size_t n) {
  while (n) {
    ssize_t k = write(fd, p, n);
    if (k < 0) { if (errno == EINTR) continue; return false; }
    p += k; n -= size_t(k);
  }
  return true;
}

bool read_all(int fd, uint8_t* p, size_t n) {
  while (n) {
    ssize_t k = read(fd, p, n);
    if (k < 0) { if (errno == EINTR) continue; return false; }
    if (k == 0) return false;
    p += k; n -= size_t(k);
  }
  return true;
}
}  // namespace

// ---- Server ----------------------------------------------------------------------------------------------------
Server::Server(const std::string& path) : path_(path) { restart(); }
Server::~Server() { stop(); }

void Server::stop() {
  if (to_ >= 0) {
    uint32_t z = 0;
    (void)!write(to_, &z, 4);
    close(to_);
  }
  if (from_ >= 0) close(from_);
  if (pid_ > 0) waitpid(pid_, nullptr, 0);
  to_ = from_ = pid_ = -1;
}

bool Server::restart() {
  stop();
  int in[2], out[2];
  if (pipe(in) != 0 || pipe(out) != 0) { err_ = "pipe failed"; return false; }
  posix_spawn_file_actions_t fa;
  posix_spawn_file_actions_init(&fa);
  posix_spawn_file_actions_adddup2(&fa, in[0], 0);
  posix_spawn_file_actions_adddup2(&fa, out[1], 1);
  posix_spawn_file_actions_addclose(&fa, in[1]);
  posix_spawn_file_actions_addclose(&fa, out[0]);
  char* argv[] = {const_cast<char*>(path_.c_str()), const_cast<char*>("--serve"), nullptr};
  pid_t pid = -1;
  int rc = posix_spawn(&pid, path_.c_str(), &fa, nullptr, argv, environ);
  posix_spawn_file_actions_destroy(&fa);
  close(in[0]);
  close(out[1]);
  if (rc != 0) {
    close(in[1]); close(out[0]);
    err_ = std::string("cannot start ") + path_ + ": " + std::strerror(rc);
    return false;
  }
  pid_ = pid; to_ = in[1]; from_ = out[0];
  return true;
}

bool Server::draw(const uint8_t* units, size_t M, uint8_t* px) {
  if (!ok() && !restart()) return false;
  const size_t nf = M ? (M + NU - 1) / NU : 1;
  inbuf_.assign(4 + nf * size_t(NC), 0);
  uint32_t n32 = uint32_t(nf);
  std::memcpy(inbuf_.data(), &n32, 4);
  if (M) std::memcpy(inbuf_.data() + 4, units, M * UC);
  if (!write_all(to_, inbuf_.data(), inbuf_.size())) { err_ = "hdz_replay pipe closed"; stop(); return false; }
  frame_.resize(FRAME_BYTES);
  for (size_t f = 0; f < nf; f++) {
    if (!read_all(from_, frame_.data(), FRAME_BYTES)) { err_ = "hdz_replay returned no picture"; stop(); return false; }
    const size_t u0 = f * NU, u1 = std::min(M, u0 + NU);
    for (size_t u = u0; u < u1; u++) {           // unit u - u0 of this frame: row (u-u0)/60, column (u-u0)%60
      const size_t k = u - u0, y0 = (k / 60) * 8, x0 = (k % 60) * 16;
      uint8_t* d = px + u * 384;
      for (int y = 0; y < 8; y++) {
        const uint8_t* s = &frame_[((y0 + y) * W + x0) * 4];
        for (int x = 0; x < 16; x++, s += 4, d += 3) { d[0] = s[0]; d[1] = s[1]; d[2] = s[2]; }
      }
    }
  }
  return true;
}

// ---- UnitTable -------------------------------------------------------------------------------------------------
void UnitTable::reset(size_t cap) {
  size_t t = 16;
  while (t < 2 * cap) t <<= 1;
  if (slot_.size() != t) slot_.assign(t, 0); else std::fill(slot_.begin(), slot_.end(), 0u);
  mask_ = t - 1; cap_ = cap; n_ = 0;
  keys_.resize(cap * 62);
  px_.resize(cap * 384);
}

int64_t UnitTable::find(const uint8_t* key, uint64_t h) const {
  if (!cap_) return -1;
  for (size_t i = h & mask_;; i = (i + 1) & mask_) {
    const uint32_t s = slot_[i];
    if (!s) return -1;
    if (std::memcmp(&keys_[size_t(s - 1) * 62], key, 62) == 0) return int64_t(s - 1);
  }
}

size_t UnitTable::insert(const uint8_t* key, uint64_t h) {
  size_t i = h & mask_;
  while (slot_[i]) i = (i + 1) & mask_;
  slot_[i] = uint32_t(n_ + 1);
  std::memcpy(&keys_[n_ * 62], key, 62);
  return n_++;
}

// ---- Renderer --------------------------------------------------------------------------------------------------
Renderer::Renderer(const std::string& replay_path) {
  std::signal(SIGPIPE, SIG_IGN);                 // a dead server must give an error, not kill the viewer
  if (const char* c = std::getenv("HDZ_CACHE")) cap_ = size_t(std::max(0L, std::atol(c)));
  int ns = 3;                                     // 2026-12-27: 3 beat 2 and 4 on the bench Mac (8 cores), same pictures
  if (const char* c = std::getenv("HDZ_SERVERS")) ns = std::max(1, std::atoi(c));
  for (int i = 0; i < ns; i++) srv_.emplace_back(new Server(replay_path));
  for (auto& s : srv_) if (!s->ok()) { err_ = s->error(); break; }
  gen_[0].reset(cap_); gen_[1].reset(cap_);
}

Renderer::~Renderer() = default;

bool Renderer::ok() const {
  for (auto& s : srv_) if (!s->ok()) return false;
  return true;
}

// threads for the bookkeeping around the oracle (lookups, pixel copies): read-only or disjoint writes, so the result
// does not depend on how the work is split
static void par_for(size_t n, size_t min_chunk, const std::function<void(size_t, size_t)>& f) {
  const size_t nt = std::min<size_t>(4, std::max<size_t>(1, n / std::max<size_t>(min_chunk, 1)));
  if (nt <= 1) { f(0, n); return; }
  std::vector<std::thread> th;
  for (size_t t = 1; t < nt; t++) th.emplace_back([&, t] { f(n * t / nt, n * (t + 1) / nt); });
  f(0, n / nt);
  for (auto& x : th) x.join();
}

bool Renderer::render_units(const uint8_t* units, size_t M, std::vector<uint8_t>& px) {
  Acc acc{stats.t_all};
  px.resize(M * 384);
  stats.asked += M;
  if (fresh_.cap() < M) fresh_.reset(std::max(M, size_t(1) << 16)); else fresh_.reset(fresh_.cap());
  // where each unit's pixels come from: 0..: this round's draw, -1 - i: gen 0 entry i, -(1<<40) - i: gen 1 entry i
  constexpr int64_t kMiss = INT64_MIN;
  std::vector<int64_t> src(M);
  std::vector<uint64_t> hs(M);
  par_for(M, 4096, [&](size_t a, size_t b) {
    for (size_t i = a; i < b; i++) {
      const uint8_t* k = units + i * UC;
      const uint64_t h = hash62(k);
      hs[i] = h;
      int64_t j = gen_[0].find(k, h);
      if (j >= 0) { src[i] = -1 - j; continue; }
      j = gen_[1].find(k, h);
      src[i] = j >= 0 ? -(int64_t(1) << 40) - j : kMiss;
    }
  });
  std::vector<uint64_t> fresh_h;                  // hash of each fresh entry, in table order
  for (size_t i = 0; i < M; i++) {                // in batch order: the oracle gets the same units in the same order
    if (src[i] != kMiss) continue;
    const uint8_t* k = units + i * UC;
    const int64_t j = fresh_.find(k, hs[i]);
    if (j >= 0) { src[i] = j; continue; }
    src[i] = int64_t(fresh_.insert(k, hs[i]));
    fresh_h.push_back(hs[i]);
  }
  auto copy_from = [&](size_t a, size_t b, bool fresh) {
    for (size_t i = a; i < b; i++) {
      const int64_t s = src[i];
      if ((s >= 0) != fresh) continue;
      const uint8_t* p = s >= 0 ? fresh_.px(size_t(s))
                       : s > -(int64_t(1) << 40) ? gen_[0].px(size_t(-1 - s))
                       : gen_[1].px(size_t(-(int64_t(1) << 40) - s));
      std::memcpy(&px[i * 384], p, 384);
    }
  };
  const size_t nd = fresh_.size();
  if (nd) {
    Acc a2{stats.t_draw};
    // the fresh units' keys are contiguous in the table: split them over the servers, all drawing at once, while
    // this thread copies the cached units' pixels
    const uint8_t* keys = fresh_.key(0);
    const size_t ns = std::min(srv_.size(), std::max<size_t>(1, nd / 2000));
    std::vector<size_t> b(ns + 1);
    for (size_t s = 0; s <= ns; s++) b[s] = nd * s / ns;
    std::vector<char> okv(ns, 1);
    std::vector<std::thread> th;
    for (size_t s = 0; s < ns; s++)
      th.emplace_back([&, s] { okv[s] = srv_[s]->draw(keys + b[s] * 62, b[s + 1] - b[s], fresh_.px(b[s])); });
    copy_from(0, M, false);
    for (auto& t : th) t.join();
    for (size_t s = 0; s < ns; s++)
      if (!okv[s]) { err_ = srv_[s]->error(); return false; }
  } else {
    par_for(M, 8192, [&](size_t a, size_t b) { copy_from(a, b, false); });
  }
  stats.drawn += nd;
  if (nd) par_for(M, 8192, [&](size_t a, size_t b) { copy_from(a, b, true); });
  if (cap_ && nd) {                               // remember the new units
    if (gen_[0].size() + nd > cap_) { std::swap(gen_[0], gen_[1]); gen_[0].reset(cap_); }
    const size_t n_ins = std::min(nd, cap_ - gen_[0].size());
    std::vector<size_t> at(n_ins);
    for (size_t i = 0; i < n_ins; i++) at[i] = gen_[0].insert(fresh_.key(i), fresh_h[i]);
    par_for(n_ins, 8192, [&](size_t a, size_t b) {
      for (size_t i = a; i < b; i++) std::memcpy(gen_[0].px(at[i]), fresh_.px(i), 384);
    });
  }
  return true;
}

}  // namespace hdz
