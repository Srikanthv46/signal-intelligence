"""Batched CTB-alignment probe: many parameter sets in ONE FFmpeg run. Per config: base slice, flip at 50%,
flip at 98.5% (all first slices of a picture, CTB row 0). Correct config: the late flip first changes CTB 19
(bench)."""
import subprocess, os, numpy as np
from psgen import vps, sps, pps
from hevc import unescape, escape
from render import set_poc
HERE = os.path.dirname(os.path.abspath(__file__))
W, H, CTB = 1280, 720, 64

def flip(raw, frac):
    r = bytearray(unescape(raw[2:])); k = min(len(r) - 2, int(frac * len(r))); r[k] ^= 0x5A
    return bytes(raw[:2]) + escape(bytes(r))

FR = (0.5, 0.985)

def build(cfgs, slice0):
    out = vps(); poc = 0
    variants = [slice0] + [flip(slice0, f) for f in FR]
    for c in cfgs:
        out += sps(c) + pps(c)
        for v in variants:
            poc += 4
            out += b"\0\0\0\1" + set_poc(v, poc % 256)
    return out

def run(cfgs, slice0):
    p = subprocess.run([HERE + "/ffm.sh", "-loglevel", "quiet", "-f", "hevc", "-i", "-", "-f", "rawvideo",
                        "-pix_fmt", "gray", "-fps_mode", "passthrough", "-"], input=build(cfgs, slice0),
                       capture_output=True)
    n = len(p.stdout) // (W * H)
    Y = np.frombuffer(p.stdout[:n * W * H], np.uint8).reshape(n, H, W)[:, :CTB].astype(np.int16)
    k = 1 + len(FR)
    if n != k * len(cfgs): return None
    Y = Y.reshape(len(cfgs), k, CTB, W // CTB, CTB)[..., :60]
    res = []
    for y in Y:
        row = []
        for j in range(1, k):
            d = np.nonzero(np.abs(y[j] - y[0]).max(axis=(0, 2)) > 0)[0]
            row.append(int(d[0]) if len(d) else -1)
        res.append(row)
    return res
