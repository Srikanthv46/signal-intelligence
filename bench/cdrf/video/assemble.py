"""TCP 8888 segments {seq: hex} -> Vison frames (00 00 01 A0/A1 + 40-byte header + Annex-B H.264) -> PNG stills.

A frame is kept as far as its bytes are contiguous from its header; the decoder conceals the rest.
"""
import json
import sys

import cv2

segs = {}
for f in sys.argv[1:]:
    segs.update({int(k): bytes.fromhex(v) for k, v in json.load(open(f)).items()})
ks = sorted(segs)
print("segments", len(ks), "bytes", sum(len(v) for v in segs.values()))

# contiguous runs of the TCP byte stream
runs, cur, start = [], b"", None
for k in ks:
    if start is not None and k == start + len(cur):
        cur += segs[k]
    elif start is not None and start <= k < start + len(cur):        # overlap (retransmission)
        cur = cur[:k - start] + segs[k] + cur[k - start + len(segs[k]):]
    else:
        if start is not None:
            runs.append((start, cur))
        start, cur = k, segs[k]
if start is not None:
    runs.append((start, cur))
print("contiguous runs", len(runs), "longest", max(len(c) for _, c in runs))

import re
MAGIC = re.compile(rb"\x00\x00\x01[\xa0\xa1]")      # A1 = keyframe (SPS + PPS + IDR), A0 = P-frame


def find(c, i):
    m = MAGIC.search(c, i)
    return m.start() if m else -1


frames = []
for s, c in runs:
    i = find(c, 0)
    while i >= 0:
        j = find(c, i + 4)
        hdr = c[i:i + 44]
        size = int.from_bytes(hdr[16:20], "little") if len(hdr) >= 12 else 0
        body = c[i + 44:j if j >= 0 else len(c)]
        h, w = int.from_bytes(hdr[24:26], "little"), int.from_bytes(hdr[26:28], "little")
        nal = body[4] & 0x1F if len(body) > 4 and body[:4] == b"\0\0\0\1" else None
        frames.append(dict(seq=s + i, key=c[i + 3] == 0xA1, hdr=hdr.hex(), size=size, have=len(body), complete=j >= 0, nal=nal, w=w, h=h,
                           body=body))
        i = j
print("frames", len(frames), "complete", sum(f["complete"] for f in frames),
      "nal types", sorted({f["nal"] for f in frames if f["nal"] is not None}))
for f in frames[:12]:
    print(f["seq"], f["hdr"][:64], "size", f["size"], "have", f["have"], "nal", f["nal"], f"{f['w']}x{f['h']}")

# one Annex-B stream, frames in TCP order, the first decodable from an SPS / IDR onwards
es = b"".join(f["body"] for f in frames)
open("video.h264", "wb").write(es)
cap = cv2.VideoCapture("video.h264", cv2.CAP_FFMPEG)
n = 0
while True:
    ok, img = cap.read()
    if not ok:
        break
    cv2.imwrite(f"frame_{n:03d}.png", img)
    n += 1
print("decoded pictures", n)
json.dump([{k: v for k, v in f.items() if k != "body"} for f in frames], open("frames.json", "w"), indent=0)
