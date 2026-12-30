"""Constrained search of the encoder's SPS/PPS fields from received P-slice headers (bench).
Fixed from the bit analysis: dependent_slice_segments_enabled=1, 8-bit slice address (240 CTBs = 1280x720 @ CTB64),
P slices, 8-bit POC LSB. Searches the remaining fields; every slice must end in a valid byte_alignment()."""
import sys, json, glob, itertools, math
from assemble import segments, nal_list
from hevc import BR, unescape

def tail(raw, c):
    r = BR(raw)
    first = r.u(1); r.ue()
    if not first:
        if r.u(1): return None           # dependent slice segment: header ends here (not expected)
        r.u(8)
    st = r.ue()
    if st != 1: return None
    poc = r.u(8)
    f = r.u(1)
    if f:
        if c['num_st'] == 0: return None
        if c['num_st'] > 1: r.u(math.ceil(math.log2(c['num_st'])))
    else:
        if c['num_st'] > 0 and r.u(1): return None
        a = r.ue(); b = r.ue()
        if a > 8 or b > 8: return None
        for _ in range(a + b): r.ue(); r.u(1)
    if c['lt']:
        n = r.ue()
        if n > 2: return None
        for _ in range(n):
            r.u(8); r.u(1)
            if r.u(1): r.ue()
    tm = r.u(1) if c['tmvp'] else 0
    sao = (r.u(1) | r.u(1)) if c['sao'] else 0
    nl0 = c['nref'] - 1
    if r.u(1): nl0 = r.ue()
    if nl0 > 15: return None
    if c['cabac_init']: r.u(1)
    if tm and nl0 > 0: r.ue()
    mm = r.ue()
    if mm > 4: return None
    qpd = r.se()
    if abs(qpd) > 26: return None
    if c['chroma_qp']: r.se(); r.se()
    dis = c['dbk_dis']
    if c['dbk_override'] and r.u(1):
        dis = r.u(1)
        if not dis: r.se(); r.se()
    if c['lf_across'] and (sao or not dis): r.u(1)
    if c['wpp']:
        k = r.ue()
        if k > 64: return None
        if k:
            Lb = r.ue() + 1
            if Lb > 32: return None
            [r.u(Lb) for _ in range(k)]
    if c['ext']:
        e = r.ue()
        if e > 16: return None
        [r.u(8) for _ in range(e)]
    if r.u(1) != 1: return None
    while r.p % 8:
        if r.u(1): return None
    return (first, poc, f, nl0, tm, sao, mm, qpd, r.p // 8)

if __name__ == "__main__":
    slices = []
    for fn in sys.argv[1:]:
        for seg in segments(json.load(open(fn))):
            for p, t, n, raw in nal_list(seg)[1:]:      # skip the leading partial NAL
                if t == 1 and n > 40: slices.append(unescape(raw[2:]))
    print("slices", len(slices))
    keys = dict(num_st=range(0, 5), lt=(0, 1), tmvp=(0, 1), sao=(0, 1), nref=(1, 2, 3, 4), cabac_init=(0, 1),
                chroma_qp=(0, 1), dbk_override=(0, 1), dbk_dis=(0,), lf_across=(0, 1), wpp=(0, 1), ext=(0, 1))
    hits = []
    for vals in itertools.product(*keys.values()):
        c = dict(zip(keys, vals))
        res = []
        for raw in slices:
            t = tail(raw, c)
            if t is None: break
            res.append(t)
        else:
            hits.append((c, res))
    print("candidates", len(hits))
    for c, res in hits[:40]:
        print(c, "| e.g.", res[:3])
