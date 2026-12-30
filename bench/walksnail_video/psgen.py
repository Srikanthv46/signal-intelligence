"""Write HEVC VPS/SPS/PPS for a candidate encoder configuration (bench). Fields measured from the slices are fixed
defaults; the rest are parameters. Output: Annex-B bytes."""
from hevc import BW, escape

def _ptl(w, level=123):
    w.u(2, 0); w.u(1, 0); w.u(5, 1)                    # Main
    w.u(32, 0x60000000)                                # compat flags 1, 2
    w.u(1, 1); w.u(1, 0); w.u(1, 0); w.u(1, 1)         # progressive, interlaced, non-packed, frame-only
    w.u(43, 0); w.u(1, 0)
    w.u(8, level)

def _nal(t, w):
    rb = w.bits + [1]                                  # rbsp_stop_one_bit
    w.bits = rb
    return b"\x00\x00\x00\x01" + bytes([t << 1, 1]) + escape(w.bytes())

def vps():
    w = BW()
    w.u(4, 0); w.u(1, 1); w.u(1, 1); w.u(6, 0); w.u(3, 0); w.u(1, 1); w.u(16, 0xFFFF)
    _ptl(w)
    w.u(1, 1); w.ue(4); w.ue(0); w.ue(0)               # sub_layer_ordering_info
    w.u(6, 0); w.ue(0); w.u(1, 0); w.u(1, 0)
    return _nal(32, w)

def sps(c):
    w = BW()
    w.u(4, 0); w.u(3, 0); w.u(1, 1); _ptl(w)
    w.ue(0); w.ue(1)                                   # sps id, 4:2:0
    w.ue(c.get('w', 1280)); w.ue(c.get('h', 720)); w.u(1, 0)
    bd = c.get('bitdepth', 8) - 8; w.ue(bd); w.ue(bd)                 # bit depth
    w.ue(c.get('poc', 8) - 4)
    w.u(1, 1); w.ue(4); w.ue(0); w.ue(0)
    mcb = c.get('mincb', 3); w.ue(mcb - 3); w.ue(6 - mcb)          # min CB, CTB 64
    mtb = c.get('mintb', 2); w.ue(mtb - 2); w.ue(c.get('maxtb', 5) - mtb)   # min/max TB
    w.ue(c.get('thd_inter', 1)); w.ue(c.get('thd_intra', 1))
    w.u(1, 0)                                          # scaling lists
    w.u(1, c.get('amp', 0)); w.u(1, c.get('sao', 0)); w.u(1, 0)   # amp, sao, pcm
    w.ue(1)                                            # one short-term RPS: {-1}
    w.ue(1); w.ue(0); w.ue(0); w.u(1, 1)
    w.u(1, 0); w.u(1, c.get('tmvp', 0)); w.u(1, c.get('strong', 1))
    w.u(1, 0); w.u(1, 0)                               # vui, extension
    return _nal(33, w)

def pps(c):
    w = BW()
    w.ue(0); w.ue(0)
    w.u(1, 1)                                          # dependent_slice_segments_enabled (measured)
    w.u(1, 0); w.u(3, 0)
    w.u(1, c.get('sdh', 0)); w.u(1, c.get('cabac_init', 0))
    w.ue(c.get('nref', 1) - 1); w.ue(0)
    w.se(c.get('init_qp', 0))
    w.u(1, 0); w.u(1, c.get('tskip', 0))
    w.u(1, c.get('cuqp', 0))
    if c.get('cuqp', 0): w.ue(c.get('cuqp_depth', 0))
    w.se(0); w.se(0); w.u(1, c.get('chroma_qp', 0))
    w.u(1, 0); w.u(1, 0); w.u(1, c.get('tqb', 0))     # weighted pred/bipred, transquant bypass
    w.u(1, 0); w.u(1, c.get('wpp', 0))                 # tiles, entropy sync
    w.u(1, c.get('lf_across', 0))
    if c.get('dbk_override', 0):
        w.u(1, 1); w.u(1, 1); w.u(1, 0); w.se(0); w.se(0)
    else:
        w.u(1, 0)
    w.u(1, 0); w.u(1, 0); w.ue(0)                      # scaling list, lists modification, parallel merge
    w.u(1, c.get('ext', 0)); w.u(1, 0)
    return _nal(34, w)

def se_patch():
    pass

BW.se = lambda s, v: s.ue(2*v - 1 if v > 0 else -2*v)

def param_sets(c):
    return vps() + sps(c) + pps(c)
