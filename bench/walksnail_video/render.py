"""Render received HEVC pictures with candidate parameter sets via OpenCV's FFmpeg (bench).
usage: render.py <out_prefix> <snapshot.json>... ; config via env WS_CFG (JSON)."""
import os, sys, json, subprocess, tempfile
import numpy as np
from assemble import segments, nal_list
from psgen import param_sets

def pictures(js_list):
    """Complete pictures: from a slice with first_slice_segment_in_pic_flag=1 up to the next one (contiguous only)."""
    pics = []
    for js in js_list:
        for seg in segments(js):
            nl = nal_list(seg)[1:]                       # drop leading partial NAL
            cur = None
            for p, t, n, raw in nl:
                if t == 1 and raw[2] & 0x80:             # first slice of a picture
                    if cur: pics.append(cur)
                    cur = [raw]
                elif cur is not None and t in (0, 1, 39, 40):
                    cur.append(raw)
            if cur: pics.append(cur)
    return pics

def stream(c, pics):
    out = param_sets(c)
    for pic in pics:
        for raw in pic:
            out += b"\x00\x00\x00\x01" + raw
    return out

DEC = r'''
import cv2, sys, numpy as np
cap = cv2.VideoCapture(sys.argv[1]); n = 0
while True:
    ok, fr = cap.read()
    if not ok: break
    cv2.imwrite(sys.argv[2] + "_%02d.png" % n, fr); n += 1
print("FRAMES", n)
'''

def decode(bs, prefix):
    with tempfile.NamedTemporaryFile(suffix=".hevc", delete=False) as f:
        f.write(bs)
    p = subprocess.run([sys.executable, "-c", DEC, f.name, prefix], capture_output=True, text=True)
    os.unlink(f.name)
    n = int(p.stdout.split("FRAMES")[-1]) if "FRAMES" in p.stdout else 0
    return n, p.stderr

if __name__ == "__main__":
    c = json.loads(os.environ.get("WS_CFG", "{}"))
    pics = pictures([json.load(open(f)) for f in sys.argv[2:]])
    n, err = decode(stream(c, pics), sys.argv[1])
    lines = [l for l in err.splitlines() if l.strip()]
    print("pictures", len(pics), "slices", [len(p) for p in pics], "decoded", n, "stderr lines", len(lines))
    for l in lines[:12]: print("  ", l)

from hevc import unescape, escape

def set_poc(raw, poc):
    """Rewrite the 8-bit slice_pic_order_cnt_lsb of a P slice (layout measured: first slice -> bit 5,
    others -> bit 14 after first/pps/dependent/8-bit address/slice_type)."""
    if (raw[0] >> 1) & 0x3f != 1:
        return raw
    r = bytearray(unescape(raw[2:]))
    first = r[0] >> 7
    st_pos = 2 if first else 11
    bit = lambda i: (r[i >> 3] >> (7 - (i & 7))) & 1
    assert [bit(st_pos + i) for i in range(3)] == [0, 1, 0], "slice_type is not P"
    pos = st_pos + 3
    for i in range(8):
        b = (poc >> (7 - i)) & 1; k = pos + i
        r[k >> 3] = (r[k >> 3] & ~(1 << (7 - (k & 7)))) | (b << (7 - (k & 7)))
    return bytes(raw[:2]) + escape(bytes(r))

def chained(c, pics, start_poc=1):
    out = param_sets(c)
    for i, pic in enumerate(pics):
        for raw in pic:
            out += b"\x00\x00\x00\x01" + set_poc(raw, (start_poc + i) % 256)
    return out
