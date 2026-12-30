"""Kepyur `hdz_replay --serve` as a black box (GPL-2.0, a separate process, never imported or linked): units in,
pixels out. Used only to measure the HDZero pixel stage for our own implementation (bench decision 2026-12-09:
Kepyur is an output oracle; every constant re-measured).

    o = Oracle(); px = o.draw(units)    # units: (M, 62) uint8 descrambled cells (0..15) -> (M, 8, 16, 3) uint8
"""
from __future__ import annotations

import os
import struct
import subprocess

import numpy as np

UC, NC, NU, W, H = 62, 334180, 5390, 960, 720
DEFAULT = os.path.join(os.path.dirname(__file__), "../../../ext/hdz_scratch/kbuild/hdz_replay")


class Oracle:
    def __init__(self, path: str | None = None):
        self.p = subprocess.Popen([path or os.environ.get("HDZ_REPLAY", DEFAULT), "--serve"],
                                  stdin=subprocess.PIPE, stdout=subprocess.PIPE)

    def draw(self, units: np.ndarray) -> np.ndarray:
        units = np.asarray(units, np.uint8).reshape(-1, UC)
        m = len(units)
        nf = max(1, -(-m // NU))
        buf = np.zeros((nf, NC), np.uint8)
        flat = buf.reshape(-1)
        flat[: m * UC] = units.reshape(-1)
        self.p.stdin.write(struct.pack("<I", nf) + buf.tobytes())
        self.p.stdin.flush()
        out = np.empty((m, 8, 16, 3), np.uint8)
        for f in range(nf):
            fr = np.frombuffer(self._read(W * H * 4), np.uint8).reshape(H, W, 4)
            for k in range(min(NU, m - f * NU)):
                y0, x0 = (k // 60) * 8, (k % 60) * 16
                out[f * NU + k] = fr[y0:y0 + 8, x0:x0 + 16, :3]
        return out

    def _read(self, n: int) -> bytes:
        b = bytearray()
        while len(b) < n:
            c = self.p.stdout.read(n - len(b))
            if not c:
                raise RuntimeError("hdz_replay closed")
            b += c
        return bytes(b)

    def close(self):
        if self.p.poll() is None:
            self.p.stdin.write(struct.pack("<I", 0)); self.p.stdin.flush(); self.p.stdin.close(); self.p.wait()
