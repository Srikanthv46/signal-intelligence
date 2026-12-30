"""Where does the parser stop reading a slice, relative to the 280-byte record boundaries? (bench)"""
import glob, json, numpy as np
import ctbprobe as P
from assemble import segments, nal_list
from hevc import unescape, escape
files = sorted(glob.glob('../../../tmp/walksnail_out/WALKSNAIL_*.json'))
CFG = [{'sao': 0, 'cabac_init': 1, 'chroma_qp': 1, 'amp': 0, 'thd_inter': 1, 'thd_intra': 2, 'sdh': 1},
       {'sao': 0, 'cabac_init': 0, 'dbk_override': 1, 'amp': 1, 'thd_inter': 2, 'thd_intra': 1, 'sdh': 1, 'tskip': 1, 'cuqp': 1, 'init_qp': -14, 'strong': 0}]
def flipb(raw, k):
    r = bytearray(raw); r[k] ^= 0xA5; return bytes(r)
n = 0
for f in files:
    js = json.load(open(f))
    # bank boundaries in each segment
    for seg_i, seg in enumerate(segments(js)):
        nl = nal_list(seg)
        for p, t, ln, raw in nl[1:-1]:
            if t != 1 or not (raw[2] & 0x80) or ln < 3000: continue
            start = p + 3                                 # raw[0] position in seg
            for c in CFG:
                ps = P.param_sets(c)
                base = P.decode_y(ps + b"\0\0\0\1" + raw)
                ch = lambda k: P.first_change(base, P.decode_y(ps + b"\0\0\0\1" + flipb(raw, k)), 0) >= 0
                lo, hi = 8, min(len(raw) - 2, 3000)
                if ch(hi): print("reads past", hi); continue
                while hi - lo > 1:
                    m = (lo + hi) // 2
                    lo, hi = (m, hi) if ch(m) else (lo, m)
                print(f[-30:-5], "slice@seg", start, "len", len(raw), "parse ends at raw byte", lo, "seg pos", start + lo)
            n += 1
            break
        if n >= 6: break
    if n >= 6: break
