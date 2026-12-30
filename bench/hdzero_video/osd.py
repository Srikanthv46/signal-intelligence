"""HDZero OSD for the live view (bench, interim 2026-12-18).

The OSD is not in the picture: the flight controller's characters (a 50 x 18 grid) travel in the data link and the
goggles draw them over the picture. Until we decode the data link ourselves, Kepyur's `hdz_replay --osd` (GPL-2.0)
reads them, run as a SEPARATE PROGRAM on the block (never imported or linked), like the pixels.

    osd = OsdOverlay(carrier_hz, replay)
    osd.submit(iq, fs, fc)          # newest block to the worker (dropped while it is busy): never delays the picture
    screen_rgb = osd.compose(rgb)   # 1280 x 720: the picture centred as in the goggles, the characters on top

Layout as the goggles: 1280 x 720 screen, picture centred, 50 x 18 grid of 24 x 36 glyphs from (20, 40); a cell
keeps its character until a new one arrives (the transmitter sends parts of the screen at a time). Measured on the
bench 2026-12-18: 20 blocks fill the screen (flight mode, voltages, RSSI/LQ, GPS, horizon, warnings).
Kepyur reads 40 MSps ci16 scaled x16 (as for the oracle bits); `HDZ_OSD=0` turns the OSD off.
"""
from __future__ import annotations

import os
import re
import subprocess
import tempfile
import threading
from fractions import Fraction
from pathlib import Path

import numpy as np

_HERE = Path(__file__).resolve().parent
ROWS, COLS, GW, GH, X0, Y0, SW, SH = 18, 50, 24, 36, 20, 40, 1280, 720
_CODES = re.compile(r"codes (\d+) (.*)")
_PACKETS = re.compile(r"link packets (\d+)")


def default_font() -> Path:
    env = os.environ.get("HDZ_OSD_FONT")
    if env:
        return Path(env).expanduser()
    return _HERE.parents[2] / "ext" / "hdz_scratch" / "font" / "ARDU_000.bmp"


def enabled() -> bool:
    return os.environ.get("HDZ_OSD", "1") != "0"


def parse_codes(text: str, screen: np.ndarray) -> int:
    """Kepyur's `HDZ_OSD_CODES` lines into the screen (a non-zero code replaces the cell). Returns the packets."""
    for line in text.splitlines():
        m = _CODES.match(line)
        if m:
            r = int(m.group(1))
            if 0 <= r < ROWS:
                v = np.array(m.group(2).split(), np.int32)[:COLS]
                screen[r, :len(v)] = np.where(v > 0, v, screen[r, :len(v)])
    m = _PACKETS.search(text)
    return int(m.group(1)) if m else 0


class OsdOverlay:
    def __init__(self, carrier_hz: float, replay: str | Path, font: str | Path | None = None):
        self.carrier_hz = float(carrier_hz)
        self.replay = Path(replay)                      # the same oracle program as the pixels
        self.screen = np.zeros((ROWS, COLS), np.int32)
        self.packets = 0
        self.error = ""
        self._lock = threading.Lock()
        self._busy = False
        self._tmp = Path(tempfile.gettempdir()) / f"hdz_osd_{os.getpid()}_{id(self)}.cs16"
        self._glyphs = self._load_font(Path(font) if font else default_font())

    @staticmethod
    def _load_font(path: Path):
        """Glyph c -> (rgb 36 x 24 x 3, mask): the font is 16 glyphs per row, background colour 127."""
        if not path.is_file():
            return None
        from PIL import Image
        f = np.asarray(Image.open(path).convert("RGB"))
        out = {}
        for c in range(1, (f.shape[0] // GH) * 16):
            r, cc = divmod(c, 16)
            g = f[r * GH:(r + 1) * GH, cc * GW:(cc + 1) * GW]
            m = ~np.all(g == 127, -1)
            if m.any():
                out[c] = (g, m)
        return out

    # ---- reading (worker thread) ----------------------------------------------------------------------------
    def submit(self, x: np.ndarray, fs: float, fc: float) -> None:
        if not self.replay.is_file():
            self.error = f"OSD: {self.replay} not found"
            return
        with self._lock:
            if self._busy:
                return                                  # the worker still reads an older block: skip this one
            self._busy = True
        threading.Thread(target=self._read, args=(np.asarray(x, np.complex64), float(fs), float(fc)),
                         daemon=True).start()

    def _read(self, x, fs, fc):
        try:
            from scipy.signal import resample_poly
            r = Fraction(40e6 / fs).limit_denominator(1000)
            y = resample_poly(x, r.numerator, r.denominator) * 16
            z = np.empty(2 * len(y), np.int16)
            z[0::2] = np.clip(y.real, -32767, 32767)
            z[1::2] = np.clip(y.imag, -32767, 32767)
            z.tofile(self._tmp)
            p = subprocess.run([str(self.replay), str(self._tmp), "--offset", f"{self.carrier_hz - fc:.0f}", "--osd"],
                               env={**os.environ, "HDZ_OSD_CODES": "1"}, capture_output=True, text=True, timeout=10)
            scr = self.screen.copy()
            n = parse_codes(p.stdout + p.stderr, scr)
            with self._lock:
                self.screen = scr
                self.packets += n
            self.error = ""
        except Exception as e:                          # noqa: BLE001 - the picture goes on without OSD
            self.error = f"OSD: {type(e).__name__}: {e}"
        finally:
            try:
                self._tmp.unlink()
            except OSError:
                pass
            with self._lock:
                self._busy = False

    # ---- drawing --------------------------------------------------------------------------------------------
    def compose(self, rgb: np.ndarray) -> np.ndarray:
        """The goggles' screen: 1280 x 720, picture centred, the OSD characters on top."""
        h, w = rgb.shape[:2]
        can = np.zeros((SH, SW, 3), np.uint8)
        x0 = (SW - w) // 2
        can[:h, x0:x0 + w] = rgb[:SH, :SW]
        if self._glyphs:
            with self._lock:
                scr = self.screen.copy()
            for r, c in zip(*np.nonzero(scr)):
                gm = self._glyphs.get(int(scr[r, c]))
                if gm is None:
                    continue
                y, x = Y0 + r * GH, X0 + c * GW
                if y + GH > SH or x + GW > SW:
                    continue
                can[y:y + GH, x:x + GW][gm[1]] = gm[0][gm[1]]
        return can

    def cells(self) -> int:
        with self._lock:
            return int(np.count_nonzero(self.screen))

    def reset(self) -> None:
        with self._lock:
            self.screen[:] = 0
            self.packets = 0
