"""HDZero live picture (bench, interim): our front end + unit repair make the picture bits, Kepyur's `hdz_replay`
(GPL-2.0, a separate program, never linked or imported) turns them into pixels until our own pixel stage exists
(user decision 2026-12-18). Nothing here goes into python/ or c++/.

    dec = HdzeroDecoder.from_fields(fields)           # a digital_vtx HDZero signal's decoded.fields
    frame = dec.process(iq, fs, fc)                   # VideoFrame-like (image, rgb, meta) or None

One block (2^21 at 61.44 MSps, 34 ms) holds one whole frame plus parts of its neighbours; the whole frame is decoded.
Steps: link mixed to 0 Hz and resampled to 27 MSps -> tracking.demod_iq (timing, time-varying channel, TX mirror
image) -> frame start from the preamble copies -> cells (bit word, XOR key, per-cell error probability) ->
descramble (xor_table.npy) -> soft-decision unit repair (likeliest flips + the neighbouring frames' units, chosen
by edge fit with the surrounding blocks + flip log-likelihood, guided by the pictures shown just before where
they agree = still scene; every frame copy repaired, per unit the best; a block still far from an agreeing history
with poor radio reliability is filled from it) -> pixels by `hdz_replay --from-bits`.

The XOR table (xor_table.npy) was learned from our cells against the oracle's bits on 2026-12-09 captures; it is
to be re-measured from our own data with the pixel stage (bench README "Next").
Environment: HDZ_REPLAY = path of hdz_replay (default ../../../ext/hdz_scratch/kbuild/hdz_replay beside this repo);
HDZ_REPAIR = off | fast (default) | full; HDZ_GUIDE = 0 turns the time guidance off.
"""
from __future__ import annotations

import os
import subprocess
import sys
import tempfile
import time
from collections import deque
from dataclasses import dataclass, field
from fractions import Fraction
from pathlib import Path

import numpy as np
from scipy import fft as sfft
from scipy.signal import resample_poly
from scipy.special import erfc

_HERE = Path(__file__).resolve().parent
if str(_HERE) not in sys.path:
    sys.path.insert(0, str(_HERE))
import frontend as fe          # noqa: E402
import tracking                # noqa: E402
import osd as _osd             # noqa: E402

FS27 = 27e6
FRAME = 426                    # symbols per frame (60 fps)
NC = 334180                    # picture cells per frame
U = 62                         # cells per 16x8 unit
NU = NC // U                   # 5390 units, 60 per row
W, H = 960, 720
LV = np.array([-0.717, -0.330, 0.333, 0.725])
DATALINK = np.array([-9, -10, -11])
BOUND = np.array([-0.525, 0.0, 0.525])
REPAIR = {"off": (0, 0, 0), "fast": (16, 5, 2), "full": (40, 8, 3)}   # single flips, pair pool, rounds
# low-SNR fixes (bench 2026-12-18 captures, 0-10 dB): HDZ_TRAINW = channel-weighted training-copy test,
# HDZ_SIGNREP = soft information / repair on the sign bits
TRAINW = os.environ.get("HDZ_TRAINW", "1") != "0"
SIGNREP = os.environ.get("HDZ_SIGNREP", "1") != "0"
CR_W = 0.3
SIGFIX = os.environ.get("HDZ_SIGFIX", "0") == "1"
ALIGNREL = os.environ.get("HDZ_ALIGNREL", "1") != "0"
FINEPEN = float(os.environ.get("HDZ_FINEPEN", "1.5"))       # < 0: sign flips only
PEMAX = float(os.environ.get("HDZ_PEMAX", "0.21"))           # <= 0: no gate


def default_replay() -> Path:
    env = os.environ.get("HDZ_REPLAY")
    if env:
        return Path(env).expanduser()
    return _HERE.parents[2] / "ext" / "hdz_scratch" / "kbuild" / "hdz_replay"


def _with_osd(dec, x, fs, fc, rgb, meta):
    """The OSD (osd.py) over the picture: the goggles' 1280 x 720 screen. Off with HDZ_OSD=0."""
    o = getattr(dec, "osd", None)
    if o is None:
        lu = (0.299 * rgb[..., 0] + 0.587 * rgb[..., 1] + 0.114 * rgb[..., 2]).astype(np.uint8)
        return rgb, lu, meta
    o.submit(x, fs, fc)
    scr = o.compose(rgb)
    lu = (0.299 * scr[..., 0] + 0.587 * scr[..., 1] + 0.114 * scr[..., 2]).astype(np.uint8)
    meta = dict(meta, osd_cells=o.cells(), osd_packets=o.packets)
    if o.error:
        meta["osd_error"] = o.error
    return scr, lu, meta


@dataclass
class VideoFrame:
    image: np.ndarray                     # uint8 [720, 960] luma ([720, 1280] with the OSD: the goggles' screen)
    meta: dict = field(default_factory=dict)
    rgb: np.ndarray | None = None         # uint8 [720, 960, 3] ([720, 1280, 3] with the OSD)


def _qf(z):
    return np.clip(0.5 * erfc(np.asarray(z, np.float64) / np.sqrt(2)), 1e-12, 0.5)


def _llr(z):
    p = _qf(z)
    return np.log((1 - p) / p)


def to_27msps(x: np.ndarray, fs: float, offset_hz: float) -> np.ndarray:
    """The link at offset_hz from the block centre, mixed to 0 Hz and resampled to 27 MSps."""
    n = np.arange(len(x))
    y = np.asarray(x, np.complex64) * np.exp(-2j * np.pi * offset_hz / fs * n).astype(np.complex64)
    r = Fraction(FS27 / fs).limit_denominator(2048)
    return resample_poly(y, r.numerator, r.denominator).astype(np.complex64)


def _cr_fn(Z, okc, s, Hm):
    """Correlation of symbol m with the preamble that starts near s (template = its symbols s+1..s+8). With TRAINW,
    each carrier weighted by its channel power (bench 2026-12-18: unweighted, the noise of faded carriers pulls
    training copies below 0.5 at ~6 dB SNR and every cell after a missed copy shifts; weighted they stay >= 0.77
    while picture symbols stay <= 0.1)."""
    T0 = Z[s + 1:s + 9].mean(0)
    wk = np.mean(np.abs(Hm) ** 2, 0) if TRAINW else np.ones(Z.shape[1])

    def cr(m):
        if m < 0 or m >= len(Z):
            return np.nan
        c = okc[m] & okc[s + 1]
        a, b, w_ = T0[c], Z[m, c], wk[c]
        return np.abs(np.sum(w_ * np.conj(a) * b)) / np.sqrt(np.sum(w_ * np.abs(a) ** 2) * np.sum(w_ * np.abs(b) ** 2))
    return cr


def _thresholds():
    return (CR_W, CR_W) if TRAINW else (0.5, 0.3)


def _frame_start(Z, okc, s, Hm):
    """Frame start from the preamble copies near s: pattern symbol 0 high, 1-2 low, 3..11 high. None if absent."""
    cr = _cr_fn(Z, okc, s, Hm)
    HI, LO = _thresholds()
    cand = [a for a in range(s - 8, s + 3) if cr(a) > HI and cr(a + 1) < LO and cr(a + 2) < LO
            and all(cr(a + i) > HI for i in range(3, 12))]
    return cand[0] if cand else None


def frame_copies(Z, starts, p0, Hm):
    """Every frame copy in the block (the whole frame first-class, plus the tail of the previous and the head of the
    next frame): per cell the 4-bit word, XOR key, error probability, boundary distances / sigma and the bit masks of
    the likeliest alternative. As bench extract5 (2026-12-09)."""
    if not starts:
        return []
    ex = np.isin(fe.KS, np.concatenate([fe.EMPTY, DATALINK]))
    order = np.argsort(-fe.KS)
    hs = np.abs(Hm) / np.sqrt(np.mean(np.abs(Hm) ** 2, 0))[None, :]
    pm = fe.pilot_mask(len(Z), p0)
    I = np.argmin(np.abs(Z.real[..., None] - LV), -1)
    Q = np.argmin(np.abs(Z.imag[..., None] - LV), -1)
    okc = ~pm & ~np.isin(fe.KS, fe.EMPTY)[None, :]
    E = np.where(okc, np.abs(Z - (LV[I] + 1j * LV[Q])) ** 2, np.nan)
    with np.errstate(all="ignore"):
        sig_k = np.sqrt(np.nanmedian(E, 0) / (2 * np.log(2)))
    sig_k = np.where(np.isfinite(sig_k), sig_k, 1.0)
    if SIGFIX:
        # at low SNR the distance to the decided point underestimates the noise (cells across a boundary look
        # close); the pilots (fixed value per carrier) give it directly: one block factor, never below 1
        # (2026-12-18: x1.07 at 12 dB, x1.58 at 6 dB SNR; x0.77 at 24 dB, kept at 1)
        rat = []
        for j in np.flatnonzero(pm.any(0) & np.isfinite(np.nanmedian(E, 0))):
            zp = Z[pm[:, j], j]
            e = zp - (np.median(zp.real) + 1j * np.median(zp.imag))
            rat.append(np.sqrt(np.median(np.abs(e) ** 2) / (2 * np.log(2))) / sig_k[j])
        if rat:
            sig_k = sig_k * max(1.0, float(np.median(rat)))
    for s in starts:                                   # a preamble cut by the block start: try the next one
        f0 = _frame_start(Z, okc, s, Hm)
        if f0 is not None:
            break
    else:
        return []
    cr = _cr_fn(Z, okc, s, Hm)
    HI, LO = _thresholds()
    copies = []
    for fs0 in (f0 - FRAME, f0, f0 + FRAME, f0 + 2 * FRAME):
        if fs0 >= len(Z) or fs0 + FRAME <= 0:
            continue
        crs = np.array([cr(fs0 + k) for k in range(FRAME)])
        if TRAINW:
            # the preamble is frame symbols 3..15 or 3..16 (picture from 16 with 3 training copies in the frame,
            # from 17 with 2: always 406 picture symbols; 2026-12-09, all frames): one test on symbol 16, so a
            # noisy dip inside the run cannot start the picture early (bench 2026-12-18)
            first = 17 if crs[16] > HI else 16
        else:
            first = 3
            while first < FRAME and (crs[first] > HI or (np.isnan(crs[first]) and first < 16)):
                first += 1
        syms = [fs0 + k if not np.isnan(crs[k]) else None for k in range(first, FRAME) if not crs[k] > HI]
        w = np.zeros(NC, np.uint8); keys = np.zeros(NC, np.int32); pe = np.ones(NC, np.float32)
        zi = np.zeros(NC); zq = np.zeros(NC); mi = np.zeros(NC, np.uint8); mq = np.zeros(NC, np.uint8)
        zfi = np.zeros(NC); zfq = np.zeros(NC)
        pos = 0
        for m in syms:
            if pos >= NC:
                break
            if m is None:
                pos += int(np.sum(~pm[0, order] & ~ex[order]))
                continue
            j = order[~pm[m, order] & ~ex[order]]
            i, q, z = I[m, j], Q[m, j], Z[m, j]
            b = [(q == 0) | (q == 3), (i == 0) | (i == 3), q >= 2, i >= 2]
            ww = sum(bb.astype(np.uint8) << (3 - t) for t, bb in enumerate(b))
            aI = np.abs(z.real[:, None] - BOUND); aQ = np.abs(z.imag[:, None] - BOUND)
            dI, dQ = aI.min(1), aQ.min(1)
            sc = sig_k[j] / np.maximum(hs[m, j], 0.05)
            L = min(len(j), NC - pos)
            sl = slice(pos, pos + L)
            w[sl] = ww[:L]
            keys[sl] = (((m + p0) % 4) * 1024 + fe.KS[j] + 512)[:L]
            if SIGNREP:
                # soft information of the sign bits only (bench 2026-12-18): they carry the unit's structure, the
                # outer/inner bits only refine pixel values (one flip: |dpx| 1-2, never a damaged unit; one sign
                # flip: up to 57 % of units damaged). Alternative = the nearest point across zero (an outer point
                # becomes inner: sign + outer bit).
                dI, dQ = np.abs(z.real), np.abs(z.imag)
                pe[sl] = np.minimum(0.999, _qf(dI / sc) + _qf(dQ / sc))[:L]
                mi[sl] = np.where(dI < BOUND[2], 1, 5)[:L]; mq[sl] = np.where(dQ < BOUND[2], 2, 10)[:L]
            else:
                pe[sl] = np.minimum(1, _qf(dI / sc) + _qf(dQ / sc))[:L]
                mi[sl] = np.where(aI.argmin(1) == 1, 1, 4)[:L]; mq[sl] = np.where(aQ.argmin(1) == 1, 2, 8)[:L]
            zi[sl] = (dI / sc)[:L]; zq[sl] = (dQ / sc)[:L]
            zfi[sl] = (np.abs(np.abs(z.real) - BOUND[2]) / sc)[:L]; zfq[sl] = (np.abs(np.abs(z.imag) - BOUND[2]) / sc)[:L]
            pos += L
        if (pe < 1).sum() < U * 20:
            continue
        copies.append(dict(rel=(fs0 - f0) // FRAME, w=w, keys=keys, pe=pe, zi=zi, zq=zq, mi=mi, mq=mq, zfi=zfi, zfq=zfq,
                           whole=bool(np.all(~np.isnan(crs))),
                           complete=all(m is not None for m in syms) and pos >= NC))
    return copies


def _units(im):
    return im.reshape(90, 8, 60, 16, 3).transpose(0, 2, 1, 3, 4).reshape(5400, 8, 16, 3)[:NU]


def _from_units(u):
    full = np.zeros((5400, 8, 16, 3), np.float32)
    full[:NU] = u
    return full.reshape(90, 60, 8, 16, 3).transpose(0, 2, 1, 3, 4).reshape(H, W, 3)


def _border_cost(cand, ref):
    """Per unit: mean |difference| across its four edges, its pixels from cand, its neighbours' from ref."""
    Cb = cand.reshape(90, 8, 60, 16, 3); Rb = ref.reshape(90, 8, 60, 16, 3)
    C = np.zeros((90, 60)); M = np.zeros((90, 60))
    C[1:] += np.abs(Cb[1:, 0] - Rb[:-1, 7]).mean((-1, -2), dtype=np.float64); M[1:] += 1
    C[:-1] += np.abs(Cb[:-1, 7] - Rb[1:, 0]).mean((-1, -2), dtype=np.float64); M[:-1] += 1
    C[:, 1:] += np.abs(Cb[:, :, 1:, 0] - Rb[:, :, :-1, 15]).mean((1, -1), dtype=np.float64); M[:, 1:] += 1
    C[:, :-1] += np.abs(Cb[:, :, :-1, 15] - Rb[:, :, 1:, 0]).mean((1, -1), dtype=np.float64); M[:, :-1] += 1
    return (C / np.maximum(M, 1)).ravel()[:NU]


_UY, _UX = np.divmod(np.arange(NU), 60)
_BF = {}


def _onehot_fft(cells, L):
    """rfft of the 16 one-hot planes of a frame's cells (cached for the last frame: both copies align to it)."""
    key = (id(cells), L)
    if key not in _BF:
        B = np.zeros((16, L), np.float32); B[cells, np.arange(len(cells))] = 1
        _BF.clear(); _BF[key] = sfft.rfft(B, axis=1, workers=2)
    return _BF[key]


def _border_units(cpx, uidx, img):
    """_border_cost for chosen units only: the candidate pixels cpx (M, 8, 16, 3) of units uidx against their
    neighbours in img (the 90 x 60 grid, the 10 unused units at the end are black, as in _from_units)."""
    G = np.zeros((90, 60, 8, 16, 3), np.float32)
    G.reshape(5400, 8, 16, 3)[:NU] = _units(img)
    y, x = _UY[uidx], _UX[uidx]
    C = np.zeros(len(uidx)); M = np.zeros(len(uidx))
    m = y > 0
    C[m] += np.abs(cpx[m, 0] - G[y[m] - 1, x[m], 7]).mean((-1, -2), dtype=np.float64); M[m] += 1
    m = y < 89
    C[m] += np.abs(cpx[m, 7] - G[y[m] + 1, x[m], 0]).mean((-1, -2), dtype=np.float64); M[m] += 1
    m = x > 0
    C[m] += np.abs(cpx[m, :, 0] - G[y[m], x[m] - 1, :, 15]).mean((-1, -2), dtype=np.float64); M[m] += 1
    m = x < 59
    C[m] += np.abs(cpx[m, :, 15] - G[y[m], x[m] + 1, :, 0]).mean((-1, -2), dtype=np.float64); M[m] += 1
    return C / np.maximum(M, 1)


class HdzeroDecoder:
    whole_blocks = True                                 # file playback: give it whole captures (one block each)
    # time guidance (bench fix3, 2026-12-18): weight of the distance to the history median, max history spread for a
    # "still" unit, weight of a copy's radio unreliability in the per-unit choice, concealment thresholds
    LAM, SPREAD, CPE, CONC, CONCR, NHIST = 0.3, 10.0, 0.3, 25.0, 1.0, 4

    def __init__(self, carrier_hz: float, replay: Path | None = None, repair: str | None = None, T: float = 3.0,
                 guide: bool | None = None):
        self.carrier_hz = float(carrier_hz)
        self.replay = Path(replay) if replay else default_replay()
        if not self.replay.is_file():
            raise FileNotFoundError(f"hdz_replay not found at {self.replay} (set HDZ_REPLAY)")
        self.osd = _osd.OsdOverlay(self.carrier_hz, self.replay) if _osd.enabled() else None
        self.repair = (repair or os.environ.get("HDZ_REPAIR", "fast")).lower()
        if self.repair not in REPAIR:
            raise ValueError(f"HDZ_REPAIR must be one of {sorted(REPAIR)}")
        self.guide = (os.environ.get("HDZ_GUIDE", "1") != "0") if guide is None else bool(guide)
        self.T = T
        self.xor = np.load(_HERE / "xor_table.npy")
        self.history: deque = deque(maxlen=self.NHIST)  # recent pictures (units, before concealment)
        self._tmp = Path(tempfile.gettempdir()) / f"hdz_live_{os.getpid()}_{id(self)}.bits"
        self._srv = None                                # the oracle kept running (None: not started, False: none)

    @classmethod
    def from_fields(cls, fields: dict, **kw):
        """The C++ decoder (libhdz_live) when built and up to date ($HDZ_BACKEND = auto | cpp | python), else this."""
        mhz = fields.get("carrier_mhz") or fields.get("center_mhz")
        if mhz is None:
            raise KeyError("carrier_mhz")
        want = os.environ.get("HDZ_BACKEND", "auto").lower()
        if want in ("auto", "cpp"):
            dec, why = CppDecoder.load(float(mhz) * 1e6, **kw)
            if dec is not None:
                return dec
            if want == "cpp":
                raise RuntimeError(f"C++ HDZero decoder unavailable: {why}")
        return cls(float(mhz) * 1e6, **kw)

    # ---- pixels (oracle program) ------------------------------------------------
    def render(self, cells: np.ndarray) -> np.ndarray:
        """One whole frame of cells -> pixels [720, 960, 3]."""
        return _from_units(self.render_units(np.asarray(cells, np.uint8)[:NU * U].reshape(NU, U)))

    def render_units(self, units: np.ndarray) -> np.ndarray:
        """Any number of units (M, 62 cells) -> pixels (M, 8, 16, 3), in one call of the oracle program. A unit's
        pixels do not depend on its place in the frame (measured 2026-12-18: 770 of 770 moved units identical), so
        units are packed NU to a frame."""
        M = len(units)
        nf = max(1, -(-M // NU))
        buf = np.zeros((nf * NU, U), np.uint8)
        buf[:M] = units
        o = self._serve(buf, nf)
        if o is None:
            buf.tofile(self._tmp)
            o = subprocess.run([str(self.replay), "--from-bits", str(self._tmp)], capture_output=True, timeout=60).stdout
        if len(o) < nf * W * H * 4:
            raise RuntimeError("hdz_replay returned no picture")
        fr = np.frombuffer(o[:nf * W * H * 4], np.uint8).reshape(nf, H, W, 4)[..., :3]
        px = fr.reshape(nf, 90, 8, 60, 16, 3).transpose(0, 1, 3, 2, 4, 5).reshape(nf, 5400, 8, 16, 3)[:, :NU]
        return px.reshape(nf * NU, 8, 16, 3)[:M].astype(np.float32)

    def _serve(self, buf, nf):
        """One batch through the oracle kept running (`hdz_replay --serve`: uint32 n, n frames of cells in, n RGBX
        frames out). None if the program has no serve mode."""
        if self._srv is False:
            return None
        try:
            if self._srv is None:
                self._srv = subprocess.Popen([str(self.replay), "--serve"], stdin=subprocess.PIPE,
                                             stdout=subprocess.PIPE, stderr=subprocess.DEVNULL)
            self._srv.stdin.write(np.uint32(nf).tobytes() + buf.tobytes())
            self._srv.stdin.flush()
            o = self._srv.stdout.read(nf * W * H * 4)
            if len(o) < nf * W * H * 4:
                raise OSError("short read")
            return o
        except OSError:
            try:
                self._srv.kill()
            except Exception:                           # noqa: BLE001
                pass
            self._srv = False
            return None

    # ---- frame copies -------------------------------------------------------------
    @staticmethod
    def _align(c, base_cells):
        """A partial copy (previous frame's tail / next frame's head) placed on the whole frame's cell grid by
        agreement (variable-length units: only same-content units agree), with its soft information.
        None if it does not align."""
        seen = np.flatnonzero(c["pe"] < 1)
        idx = seen[::5]
        # agreement for every shift -3000..3000 (the copy's sampled cells against the base's), exact counts by FFT
        # correlation of the 16 one-hot planes: identical to comparing shift by shift
        L = 1 << 19
        A = np.zeros((16, L), np.float32); A[c["cells"][idx], idx] = 1
        Bf = _onehot_fft(base_cells, L)
        cnt = sfft.irfft((np.conj(sfft.rfft(A, axis=1, workers=2)) * Bf).sum(0), L, workers=2)
        shifts = np.arange(-3000, 3001)
        agree = np.rint(cnt[shifts % L])
        ok = np.searchsorted(idx, NC - shifts) - np.searchsorted(idx, -shifts)   # 0 <= idx + sh < NC
        ratio = np.where(ok >= 500, agree / np.maximum(ok, 1), -1.0)
        i = int(np.argmax(ratio))
        best = (int(shifts[i]), float(ratio[i])) if ratio[i] > 0 else (0, 0.0)
        a0 = np.mean(c["cells"][idx] == base_cells[idx])
        old_ok = best[1] >= 0.17 and best[1] >= 1.5 * min(a0, 0.12)
        # low SNR (bench 2026-12-18): the right shift still stands out (~2x the median agreement at 6 dB SNR) while
        # its absolute agreement drops to 0.14-0.16 (noisy fine bits); shifts with no match stay near the median
        rel_ok = ALIGNREL and best[1] >= 0.12 and best[1] >= 1.6 * float(np.median(ratio[ratio > 0]))
        if not (old_ok or rel_ok):
            return None
        src = np.arange(NC); dst = src + best[0]
        ok = (dst >= 0) & (dst < NC) & (c["pe"] < 1)
        al = {}
        for k, fill in (("cells", 0), ("pe", 1), ("zi", 0), ("zq", 0), ("mi", 0), ("mq", 0), ("zfi", 0), ("zfq", 0)):
            v = np.full(NC, fill, c[k].dtype); v[dst[ok]] = c[k][src[ok]]; al[k] = v
        al["have"] = (al["pe"][:NU * U] < 1).reshape(NU, U).all(1)
        return al

    # ---- repair -----------------------------------------------------------------
    def _repair(self, cp, alts=(), tref=None, tw=None):
        """Soft-decision repair of one frame copy: per unit the candidate (decided cells, likeliest flips, the other
        copies' units) minimising edge mismatch / T + LAM * tw * |unit - tref| + flip log-likelihood ratios; a
        candidate wins over the unit's best so far only if better by 0.5, in candidate order.
        Exact shortcut: edge and time costs are >= 0, so a candidate whose own cost is past the unit's starting
        bar can never win and is not drawn; the rest are drawn together, packed as units, in one oracle call."""
        NS, NP, IT = REPAIR[self.repair]
        Uc = cp["cells"][:NU * U].reshape(NU, U).copy()
        px = self.render_units(Uc)
        changed = np.zeros(NU, bool)
        if IT == 0:
            return _from_units(px), changed
        ar = np.arange(NU)
        if SIGNREP and FINEPEN >= 0:
            # options per cell: I/Q sign flips and I/Q fine-bit flips; ranked by flip LLR, the fine-bit ones after a
            # penalty for their small pixel effect (bench 2026-12-18); the cost itself stays the flip LLR
            NO = 4
            oc = np.stack([_llr(cp["zi"]), _llr(cp["zq"]), _llr(cp["zfi"]), _llr(cp["zfq"])], -1)[:NU * U].reshape(NU, U * NO)
            nn = np.zeros(NC, np.uint8)
            om = np.stack([cp["mi"], cp["mq"], nn + 4, nn + 8], -1)[:NU * U].reshape(NU, U * NO)
            pen = np.tile(np.array([0, 0, FINEPEN, FINEPEN]), U)
            order = np.argsort(oc + pen[None, :], 1, kind="stable")
        else:
            NO = 2
            oc = np.stack([_llr(cp["zi"]), _llr(cp["zq"])], -1)[:NU * U].reshape(NU, U * 2)
            om = np.stack([cp["mi"], cp["mq"]], -1)[:NU * U].reshape(NU, U * 2)
            order = np.argsort(oc, 1)
        cands = [[o] for o in range(NS)] + [[a, b] for a in range(NP) for b in range(a + 1, NP)]
        K = len(cands) + len(alts)
        cost = np.full((NU, K), np.inf)
        for k, cand in enumerate(cands):
            cost[:, k] = sum(oc[ar, order[:, o]] for o in cand)
        for a, (acells, full) in enumerate(alts):
            cost[:, len(cands) + a] = np.where(full, 1.0, np.inf)
        AU = [acells[:NU * U].reshape(NU, U) for acells, _ in alts]
        for _ in range(IT):
            img = _from_units(px)
            best0 = _border_cost(img, img) / self.T + self._tcost(px, ar, tref, tw)
            live = cost < (best0 - 0.5)[:, None]
            uu, kk = np.nonzero(live)
            if len(uu) == 0:
                break
            cells = Uc[uu].copy()
            for k in range(len(cands)):
                m = kk == k
                if not m.any():
                    continue
                for o in cands[k]:
                    oi = order[uu[m], o]
                    cells[m, oi // NO] ^= om[uu[m], oi]
            for a in range(len(alts)):
                m = kk == len(cands) + a
                cells[m] = AU[a][uu[m]]
            cpx = self.render_units(cells)
            tot = np.full((NU, K), np.inf)
            tot[uu, kk] = _border_units(cpx, uu, img) / self.T + self._tcost(cpx, uu, tref, tw) + cost[uu, kk]
            best = best0.copy(); choice = np.full(NU, -1)
            for k in range(K):                          # candidate order, as the one-candidate-at-a-time search
                win = tot[:, k] < best - 0.5
                best = np.where(win, tot[:, k], best); choice[win] = k
            u = np.flatnonzero(choice >= 0)
            if len(u) == 0:
                break
            pos = {(a, b): i for i, (a, b) in enumerate(zip(uu.tolist(), kk.tolist()))}
            sel = np.array([pos[(a, choice[a])] for a in u.tolist()])
            Uc[u] = cells[sel]; px[u] = cpx[sel]; changed[u] = True
        return _from_units(px), changed

    def _tcost(self, px, uidx, tref, tw):
        if tref is None:
            return 0.0
        return self.LAM * tw[uidx] * np.abs(px - tref[uidx]).mean((1, 2, 3), dtype=np.float64)

    # ---- one block ----------------------------------------------------------------
    def process(self, x: np.ndarray, fs: float, fc: float) -> VideoFrame | None:
        t0 = time.monotonic()
        off = self.carrier_hz - float(fc)
        if abs(off) + 11.7e6 > fs / 2:                 # the 23.4 MHz link must sit inside the block
            return None
        y = to_27msps(x, fs, off)
        try:
            Z, starts, p0, _hm, Hm = tracking.demod_iq(y)
        except Exception:                               # noqa: BLE001  (no link / no timing in this block)
            return None
        copies = frame_copies(Z, starts, p0, Hm)
        base = next((c for c in copies if c["whole"]), None)
        if base is None:                                # only preamble symbols cut by the block edge (2026-12-18)
            base = next((c for c in copies if c["complete"]), None)
        if base is None:
            return None
        # too weak for a picture: mean sign-bit error probability per cell (2026-12-18 captures: <= 0.17 the scene
        # shows, 0.17-0.21 snowy but often recognisable, above 0.21 noise only); the viewer keeps the last picture
        sign_err = float(np.mean(base["pe"][base["pe"] < 1], dtype=np.float64))
        if SIGNREP and PEMAX > 0 and sign_err > PEMAX:
            return None
        for c in copies:
            c["cells"] = (c["w"] ^ self.xor[c["keys"]]).astype(np.uint8)
        t_fe = time.monotonic() - t0
        base["have"] = np.ones(NU, bool)
        use = [base]
        if self.repair != "off":
            use += [a for a in (self._align(c, base["cells"]) for c in copies if c is not base) if a is not None]
        for c in use:
            c["R"] = c["pe"][:NU * U].reshape(NU, U).sum(1)
        # time guidance from the pictures shown just before, where they agree (a still scene there)
        tref = tw = None
        if self.guide and self.repair != "off" and len(self.history) >= 2:
            Rh = np.stack(self.history)
            tref = np.median(Rh, 0)
            spread = np.median(np.abs(Rh - tref).mean((2, 3, 4)), 0)
            tw = (spread < self.SPREAD).astype(np.float64)
        alts = [(c["cells"], c["have"]) for c in use[1:]]
        for c in use:
            c["img"], c["changed"] = self._repair(c, alts if c is base else (), tref, tw)
        if len(use) > 1:                                # per unit: the best repaired copy
            bimg = base["img"]
            sc = np.array([np.where(c["have"], _border_cost(c["img"], bimg) / self.T + self.CPE * c["R"]
                                    + (0 if tref is None else self.LAM * tw * np.abs(_units(c["img"]) - tref).mean((1, 2, 3))),
                                    np.inf) for c in use])
            pick = sc.argmin(0)
        else:
            pick = np.zeros(NU, int)
        out = np.stack([_units(c["img"]) for c in use])[pick, np.arange(NU)]
        self.history.append(out.copy())
        conc = np.zeros(NU, bool)
        if tref is not None:                            # a unit still far from an agreeing history, radio unsure
            dist = np.abs(out - tref).mean((1, 2, 3))
            Rp = np.array([c["R"] for c in use])[pick, np.arange(NU)]
            conc = (tw > 0) & (dist > self.CONC) & (Rp > self.CONCR)
            out[conc] = tref[conc]
        rgb = np.clip(_from_units(out), 0, 255).astype(np.uint8)
        luma = (0.299 * rgb[..., 0] + 0.587 * rgb[..., 1] + 0.114 * rgb[..., 2]).astype(np.uint8)
        changed = np.any([c["changed"] for c in use], 0) | (pick > 0)
        meta = dict(standard="HDZero", vsync=True, backend="ours + Kepyur pixels", repair=self.repair,
                    guided=tref is not None, units_repaired=int(changed.sum()), units_concealed=int(conc.sum()),
                    units_unreliable=int((base["R"] > 1).sum()), frame_copies=len(use), sign_err=round(sign_err, 3),
                    offset_hz=round(off), t_front_s=round(t_fe, 2), t_total_s=round(time.monotonic() - t0, 2))
        rgb, luma, meta = _with_osd(self, x, fs, fc, rgb, meta)
        return VideoFrame(image=luma, meta=meta, rgb=rgb)

    def __del__(self):
        try:
            if self._srv:
                self._srv.stdin.write(np.uint32(0).tobytes()); self._srv.stdin.close(); self._srv.wait(2)
        except Exception:                               # noqa: BLE001
            pass
        try:
            self._tmp.unlink()
        except Exception:                               # noqa: BLE001
            pass


# ---- C++ backend ---------------------------------------------------------------------------------------------------
_LIB = _HERE / "cpp" / "build" / ("libhdz_live.dylib" if sys.platform == "darwin" else "libhdz_live.so")


def cpp_lib_status():
    """(path, "") when libhdz_live is built and not older than its sources, this file, tracking.py, frontend.py;
    else (None, reason)."""
    if not _LIB.is_file():
        return None, f"{_LIB} not built"
    src = list((_HERE / "cpp").glob("*.cpp")) + list((_HERE / "cpp").glob("*.hpp")) + list((_HERE / "cpp").glob("*.h"))
    src += [_HERE / "live.py", _HERE / "tracking.py", _HERE / "frontend.py"]
    newest = max(p.stat().st_mtime for p in src if p.exists())
    if _LIB.stat().st_mtime < newest:
        return None, "libhdz_live is older than its sources (rebuild bench/hdzero_video/cpp)"
    return _LIB, ""


class CppDecoder:
    """libhdz_live through ctypes: same interface and pictures as HdzeroDecoder, in C++ (our front end, repair and
    the oracle kept running for the pixels). The call releases the GIL."""
    whole_blocks = True
    _lib = None

    @classmethod
    def load(cls, carrier_hz, replay=None, repair=None, guide=None, **_):
        path, why = cpp_lib_status()
        if path is None:
            return None, why
        try:
            return cls(carrier_hz, path, replay, repair, guide), ""
        except Exception as e:                          # noqa: BLE001
            return None, f"{type(e).__name__}: {e}"

    def __init__(self, carrier_hz, path, replay=None, repair=None, guide=None):
        import ctypes as C
        if CppDecoder._lib is None:
            lib = C.CDLL(str(path))
            lib.hdz_live_create.restype = C.c_void_p
            lib.hdz_live_create.argtypes = [C.c_double, C.c_char_p, C.c_char_p, C.c_int, C.c_int, C.POINTER(C.c_void_p)]
            lib.hdz_live_process.restype = C.c_int
            lib.hdz_live_process.argtypes = [C.c_void_p, C.c_void_p, C.c_size_t, C.c_double, C.c_double,
                                             C.POINTER(C.c_void_p), C.POINTER(C.c_void_p), C.POINTER(C.c_char_p)]
            lib.hdz_live_destroy.argtypes = [C.c_void_p]
            lib.hdz_live_reset.argtypes = [C.c_void_p]
            lib.hdz_live_free.argtypes = [C.c_void_p]
            CppDecoder._lib = lib
        self.C = C
        self.repair = (repair or os.environ.get("HDZ_REPAIR", "fast")).lower()
        mode = {"off": 0, "fast": 1, "full": 2}[self.repair]
        g = (os.environ.get("HDZ_GUIDE", "1") != "0") if guide is None else bool(guide)
        rp = str(Path(replay) if replay else default_replay())
        err = C.c_void_p()
        self.h = self._lib.hdz_live_create(float(carrier_hz), rp.encode(), str(_HERE / "xor_table.npy").encode(),
                                           mode, int(g), C.byref(err))
        if not self.h:
            msg = C.cast(err, C.c_char_p).value.decode() if err.value else "unknown error"
            if err.value:
                self._lib.hdz_live_free(err)
            raise RuntimeError(msg)
        self.carrier_hz = float(carrier_hz)
        self.osd = _osd.OsdOverlay(self.carrier_hz, rp) if _osd.enabled() else None

    def process(self, x, fs, fc):
        import json
        C = self.C
        x = np.ascontiguousarray(x, np.complex64)
        rgb, luma, meta = C.c_void_p(), C.c_void_p(), C.c_char_p()
        r = self._lib.hdz_live_process(self.h, x.ctypes.data, len(x), float(fs), float(fc),
                                       C.byref(rgb), C.byref(luma), C.byref(meta))
        if r < 0:
            raise RuntimeError(json.loads(meta.value.decode()).get("error", "C++ decoder failed"))
        if r == 0:
            return None
        a = np.ctypeslib.as_array(C.cast(rgb, C.POINTER(C.c_uint8)), (H, W, 3)).copy()
        lu = np.ctypeslib.as_array(C.cast(luma, C.POINTER(C.c_uint8)), (H, W)).copy()
        m = json.loads(meta.value.decode())
        m["repair"] = self.repair
        a, lu, m = _with_osd(self, x, fs, fc, a, m)
        return VideoFrame(image=lu, meta=m, rgb=a)

    def __del__(self):
        try:
            if self.h:
                self._lib.hdz_live_destroy(self.h)
                self.h = None
        except Exception:                               # noqa: BLE001
            pass
