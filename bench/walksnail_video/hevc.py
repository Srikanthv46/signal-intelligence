"""Minimal HEVC VPS/SPS/PPS + P/B slice-header parser and first-slice rewriter (bench)."""
import math, re

def unescape(b):
    out = bytearray(); z = 0
    for x in b:
        if z >= 2 and x == 3: z = 0; continue
        out.append(x); z = z + 1 if x == 0 else 0
    return bytes(out)

def escape(b):
    out = bytearray(); z = 0
    for x in b:
        if z >= 2 and x <= 3: out.append(3); z = 0
        out.append(x); z = z + 1 if x == 0 else 0
    return bytes(out)

class BR:
    def __init__(s, b): s.b = b; s.p = 0
    def u(s, n):
        v = 0
        for _ in range(n):
            v = (v << 1) | ((s.b[s.p >> 3] >> (7 - (s.p & 7))) & 1); s.p += 1
        return v
    def ue(s):
        z = 0
        while s.u(1) == 0: z += 1
        return (1 << z) - 1 + s.u(z)
    def se(s):
        k = s.ue(); return (k + 1)//2 if k & 1 else -(k//2)

class BW:
    def __init__(s): s.bits = []
    def u(s, n, v): s.bits += [(v >> (n-1-i)) & 1 for i in range(n)]
    def ue(s, v):
        v += 1; n = v.bit_length(); s.u(n-1, 0); s.u(n, v)
    def bytes(s):
        b = s.bits + [0]*((-len(s.bits)) % 8)
        return bytes(int("".join(map(str, b[i:i+8])), 2) for i in range(0, len(b), 8))

def nals(b):
    pos = [m.start() for m in re.finditer(b'\x00\x00\x01', b)]
    out = []
    for i, p in enumerate(pos):
        e = pos[i+1] if i+1 < len(pos) else len(b)
        n = b[p+3:e]
        while n.endswith(b'\x00'): n = n[:-1]
        out.append(n)
    return out

def ptl(r, maxsub):
    r.u(2); r.u(1); r.u(5); r.u(32); r.u(4); r.u(43); r.u(1); r.u(8)
    sp = [r.u(2) for _ in range(maxsub)]
    if maxsub > 0:
        for _ in range(maxsub, 8): r.u(2)
    for i in range(maxsub):
        if sp[i] >> 1: r.u(88)
        if sp[i] & 1: r.u(8)

def st_rps(r, idx, num, sets):
    inter = r.u(1) if idx != 0 else 0
    if inter:
        if idx == num: r.ue()
        r.u(1); r.ue()
        ref = sets[idx-1]
        n = 0
        for _ in range(ref + 1):
            f = r.u(1)
            if not f: f = r.u(1)
            if f: n += 1
        sets.append(n); return
    a = r.ue(); b = r.ue()
    for _ in range(a): r.ue(); r.u(1)
    for _ in range(b): r.ue(); r.u(1)
    sets.append(a + b)

def parse_sps(n):
    r = BR(unescape(n[2:])); s = {}
    r.u(4); maxsub = r.u(3); r.u(1); ptl(r, maxsub)
    r.ue(); s['chroma'] = r.ue()
    if s['chroma'] == 3: s['sep'] = r.u(1)
    s['w'] = r.ue(); s['h'] = r.ue()
    if r.u(1): [r.ue() for _ in range(4)]
    s['bd'] = r.ue(); r.ue(); s['poc_bits'] = r.ue() + 4
    sub = r.u(1)
    for _ in range(0 if sub else maxsub, maxsub + 1): r.ue(); r.ue(); r.ue()
    s['mincb'] = r.ue() + 3; s['ctb'] = s['mincb'] + r.ue()
    r.ue(); r.ue(); r.ue(); r.ue()
    if r.u(1):
        if r.u(1): raise ValueError('scaling list data not handled')
    r.u(1); s['sao'] = r.u(1)
    if r.u(1): r.u(4); r.u(4); r.ue(); r.ue(); r.u(1)
    num = r.ue(); s['num_st'] = num; sets = []
    for i in range(num): st_rps(r, i, num, sets)
    s['lt'] = r.u(1); s['num_lt_sps'] = 0
    if s['lt']:
        s['num_lt_sps'] = r.ue()
        if s['num_lt_sps']: raise ValueError('lt in sps')
    s['tmvp'] = r.u(1); r.u(1)
    ctb = 1 << s['ctb']
    s['ctbs'] = math.ceil(s['w']/ctb)*math.ceil(s['h']/ctb)
    return s

def parse_pps(n):
    r = BR(unescape(n[2:])); p = {}
    p['id'] = r.ue(); r.ue()
    p['dep'] = r.u(1); p['outflag'] = r.u(1); p['extra'] = r.u(3); r.u(1)
    p['cabac_init'] = r.u(1); r.ue(); r.ue(); r.se(); r.u(1); r.u(1)
    if r.u(1): r.ue()
    r.se(); r.se(); p['chroma_qp'] = r.u(1); p['wp'] = r.u(1); p['wbp'] = r.u(1); r.u(1)
    p['tiles'] = r.u(1); p['wpp'] = r.u(1)
    if p['tiles']: raise ValueError('tiles not handled')
    p['lf_across'] = r.u(1)
    p['dbk_ctrl'] = r.u(1); p['dbk_override'] = 0; p['dbk_disabled'] = 0
    if p['dbk_ctrl']:
        p['dbk_override'] = r.u(1); p['dbk_disabled'] = r.u(1)
        if not p['dbk_disabled']: r.se(); r.se()
    if r.u(1): raise ValueError('pps scaling list')
    p['lists_mod'] = r.u(1); r.ue(); p['hdr_ext'] = r.u(1)
    return p

def parse_slice(n, sps, pps):
    """Return dict with header fields and the bit position where slice data starts (after byte_alignment)."""
    t = (n[0] >> 1) & 0x3f
    raw = unescape(n[2:]); r = BR(raw); h = {'type': t}
    h['first'] = r.u(1)
    if 16 <= t <= 23: r.u(1)
    h['pps'] = r.ue()
    h['dep'] = 0; h['addr'] = 0
    h['hdr_start'] = r.p                       # bit after pps id
    if not h['first']:
        if pps['dep']: h['dep'] = r.u(1)
        h['addr'] = r.u(math.ceil(math.log2(sps['ctbs'])))
    h['rest_start'] = r.p
    if h['dep']: raise ValueError('dependent slice')
    r.u(pps['extra']); h['slice_type'] = r.ue()
    if pps['outflag']: r.u(1)
    if t not in (19, 20):
        h['poc'] = r.u(sps['poc_bits'])
        f = r.u(1)
        if not f: st_rps(r, sps['num_st'], sps['num_st'], [])   # simplified: no inter-RPS here
        elif sps['num_st'] > 1: r.u(math.ceil(math.log2(sps['num_st'])))
        if sps['lt']:
            nlt = r.ue(); h['nlt'] = nlt
            for _ in range(nlt):
                r.u(sps['poc_bits']); r.u(1)
                if r.u(1): r.ue()
        h['tmvp'] = r.u(1) if sps['tmvp'] else 0
    sao = 0
    if sps['sao']: sao = r.u(1) | (r.u(1) if sps['chroma'] else 0)
    if h['slice_type'] in (0, 1):
        nl0 = None
        if r.u(1): nl0 = r.ue(); (r.ue() if h['slice_type'] == 0 else None)
        h['nl0'] = nl0
        if pps['lists_mod']: raise ValueError('list mod')
        if h['slice_type'] == 0: r.u(1)
        if pps['cabac_init']: r.u(1)
        if h.get('tmvp'):
            if (nl0 or 0) > 0: r.ue()
        if pps['wp']: raise ValueError('weighted pred')
        r.ue()
    h['qp_delta'] = r.se()
    if pps['chroma_qp']: r.se(); r.se()
    dis = pps['dbk_disabled']
    if pps['dbk_override']:
        if r.u(1):
            dis = r.u(1)
            if not dis: r.se(); r.se()
    if pps['lf_across'] and (sao or not dis): r.u(1)
    if pps['wpp']:
        k = r.ue()
        if k: L = r.ue() + 1; [r.u(L) for _ in range(k)]
        h['entries'] = k
    if pps['hdr_ext']: [r.u(8) for _ in range(r.ue())]
    # byte_alignment: 1 then zeros
    h['align_ok'] = r.u(1) == 1
    while r.p % 8:
        if r.u(1): h['align_ok'] = False
    h['data_start'] = r.p // 8; h['raw'] = raw
    return h

def make_first(n, sps, pps, h):
    """Rewrite a slice as first_slice_segment_in_pic (drops dep flag + address)."""
    raw = h['raw']; r = BR(raw)
    w = BW(); w.u(1, 1); r.u(1)
    t = h['type']
    if 16 <= t <= 23: w.u(1, r.u(1))
    w.ue(r.ue())
    r.p = h['rest_start']
    end = h['data_start']*8
    # copy header bits up to the alignment bit
    hdr_end = end
    # find the last '1' bit before data start = alignment bit
    while True:
        hdr_end -= 1
        if (raw[hdr_end >> 3] >> (7 - (hdr_end & 7))) & 1: break
    while r.p < hdr_end: w.u(1, r.u(1))
    w.u(1, 1)
    hdr = w.bytes()
    return bytes(n[:2]) + escape(hdr + raw[h['data_start']:])
