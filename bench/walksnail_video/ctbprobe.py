"""Parameter validator: a byte flipped near the end of a slice must first change the LAST CTB of that slice.
With wrong CTB-parsing parameters the parser runs out of data early or never reaches the end (bench)."""
import glob, subprocess, os, sys, json
import numpy as np
from chain import all_pics
from psgen import param_sets
from hevc import unescape, escape

HERE = os.path.dirname(os.path.abspath(__file__))
W, H, CTB = 1280, 720, 64

def decode_y(bs):
    p = subprocess.run([HERE + "/ffm.sh", "-loglevel", "quiet", "-f", "hevc", "-i", "-", "-f", "rawvideo",
                        "-pix_fmt", "gray", "-frames:v", "1", "-"], input=bs, capture_output=True)
    if len(p.stdout) < W * H: return None
    return np.frombuffer(p.stdout[:W * H], np.uint8).reshape(H, W).astype(int)

def flip(raw, frac):
    r = bytearray(unescape(raw[2:]))
    k = min(len(r) - 2, int(frac * len(r)))
    r[k] ^= 0x5A
    return bytes(raw[:2]) + escape(bytes(r))

def addr(raw):
    r = unescape(raw[2:])
    if r[0] & 0x80: return 0
    b = int.from_bytes(r[:2], "big")
    return (b >> 5) & 0xFF                     # bits 3..10

def first_change(a, b, row):
    if a is None or b is None: return -2
    d = np.abs(a - b)[row * CTB:(row + 1) * CTB].reshape(CTB, W // CTB, CTB).max(axis=(0, 2))
    later = np.abs(a - b)[(row + 1) * CTB:].max() if row < 11 else 0
    nz = np.nonzero(d > 0)[0]
    return int(nz[0]) if len(nz) else -1

def probe(c, cases, fracs=(0.985,)):
    ps = param_sets(c); out = []
    for pic, i in cases:
        base = decode_y(ps + b"".join(b"\0\0\0\1" + r for r in pic))
        row = addr(pic[i]) // 20
        for f in fracs:
            mod = list(pic); mod[i] = flip(pic[i], f)
            out.append(first_change(base, decode_y(ps + b"".join(b"\0\0\0\1" + r for r in mod)), row))
    return out

def score(res):           # want 19 (last CTB of the row) for end flips
    return sum(r == 19 for r in res) + 0.5 * sum(r == 18 for r in res)

if __name__ == "__main__":
    files = sorted(glob.glob(HERE + "/../../../tmp/walksnail_out/WALKSNAIL_*.json"))
    pics = [p for _, p in all_pics(files)]
    cases = []
    for pic in pics:
        for i, r in enumerate(pic):
            if (r[0] >> 1) & 63 == 1 and len(r) > 1500: cases.append((pic, i))
    cases = cases[::max(1, len(cases) // 12)][:12]
    print("cases", len(cases))
    c = json.loads(sys.argv[1]) if len(sys.argv) > 1 else {}
    print(probe(c, cases, (0.5, 0.9, 0.985)))
