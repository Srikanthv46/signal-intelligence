"""Join decoded banks (seq order, gaps marked) into Annex-B streams and list NAL units."""
import sys, json, glob, os, re
from hevc import *
NAMES = {0:'TRAIL_N',1:'TRAIL_R',19:'IDR_W_RADL',20:'IDR_N_LP',21:'CRA',32:'VPS',33:'SPS',34:'PPS',35:'AUD',39:'SEI',40:'SEI_s'}

def segments(js):
    """Contiguous runs of good banks (by sequence number) -> list of bytes."""
    segs, cur, last = [], bytearray(), None
    for fr in js["frames"]:
        for b in fr["banks"]:
            if not b["good"]:
                if cur: segs.append(bytes(cur)); cur = bytearray()
                last = None; continue
            if last is not None and b["seq"] != (last + 1) % 256:
                segs.append(bytes(cur)); cur = bytearray()
            cur += bytes.fromhex(b["hex"]); last = b["seq"]
    if cur: segs.append(bytes(cur))
    return segs

def nal_list(seg):
    pos = [m.start() for m in re.finditer(b'\x00\x00\x01', seg)]
    out = []
    for i, p in enumerate(pos):
        e = pos[i+1] if i+1 < len(pos) else len(seg)
        t = (seg[p+3] >> 1) & 0x3f
        out.append((p, t, e-p, seg[p+3:p+3+e-p-3]))
    return out

if __name__ == "__main__":
    for f in sys.argv[1:]:
        js = json.load(open(f))
        for si, seg in enumerate(segments(js)):
            nl = nal_list(seg)
            print(os.path.basename(f)[19:36], "seg", si, "bytes", len(seg), "lead", nl[0][0] if nl else len(seg),
                  " ".join("%s:%d" % (NAMES.get(t, t), n) for _, t, n, _ in nl))
