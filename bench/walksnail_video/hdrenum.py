"""Enumerate slice-header layouts after POC that parse both observed headers A and B, with only
slice_qp_delta (and flag values) differing (bench)."""
import itertools
A = '1011100010011'; B = '101110001000101'
class R:
    def __init__(s, b): s.b, s.i = b, 0
    def u(s, n=1):
        if s.i + n > len(s.b): raise EOFError
        v = int(s.b[s.i:s.i+n], 2); s.i += n; return v
    def ue(s):
        z = 0
        while s.u() == 0:
            z += 1
            if z > 16: raise EOFError
        return (1 << z) - 1 + (s.u(z) if z else 0)
    def se(s):
        k = s.ue(); return (k + 1) // 2 if k & 1 else -(k // 2)
def parse(bits, f):
    r = R(bits); v = {}
    v['strps'] = r.u()
    if f['tmvp']: v['tmvp_on'] = r.u()
    if f['sao']: v['saol'] = r.u(); v['saoc'] = r.u()
    v['ovr'] = r.u()
    if v['ovr']: v['nref'] = r.ue()
    if f['cabac_init']: v['cinit'] = r.u()
    if f.get('tmvp') and v.get('tmvp_on'): pass
    v['five'] = r.ue()
    v['qpd'] = r.se()
    if f['chroma_qp']: v['cb'] = r.se(); v['cr'] = r.se()
    dis = f['pps_dbk_dis']
    if f['dbk_override']:
        v['dovr'] = r.u()
        if v['dovr']:
            dis = r.u(); v['ddis'] = dis
            if not dis: v['beta'] = r.se(); v['tc'] = r.se()
    if f['lf_across'] and (v.get('saol') or v.get('saoc') or not dis): v['lfa'] = r.u()
    if f['wpp']:
        v['nep'] = r.ue()
        if v['nep']: return None
    if f['ext']:
        v['extl'] = r.ue()
        if v['extl']: return None
    if r.i != len(bits): return None
    if v['strps'] != 1 or v['five'] > 4 or abs(v.get('cb', 0)) > 12 or abs(v.get('cr', 0)) > 12: return None
    if abs(v['qpd']) > 26: return None
    return v
keys = ['tmvp', 'sao', 'cabac_init', 'chroma_qp', 'dbk_override', 'pps_dbk_dis', 'lf_across', 'wpp', 'ext']
for combo in itertools.product((0, 1), repeat=len(keys)):
    f = dict(zip(keys, combo))
    try: a = parse(A, f); b = parse(B, f)
    except EOFError: continue
    if not a or not b: continue
    diff = [k for k in a if a.get(k) != b.get(k)]
    print({k: v for k, v in f.items() if v}, "A", a, "B", b, "diff", diff)
