"""Full 802.11b MPDUs of the drone's TCP 8888 video downlink from IQ blocks -> {seq: payload} (bench tool; usage: extract_segments.py <cdrf.dat> <first block> <last block> <out.json>, 2^21-sample blocks)."""
import sys, json, numpy as np
from spectrum_intel import analyze as A
from spectrum_intel.decode import registry
from spectrum_intel.io.sigmf import Capture
from spectrum_intel.receivers.wifi import payload as WP
FULL = []
orig = WP.parse_mac
def wrap(m):
    d = orig(m); FULL.append(bytes(m)); return d
WP.parse_mac = wrap
PL = [p for p in registry.plugins() if p.name == 'wifi_dsss']

def segs(full):
    out = []
    for b in full:
        if len(b) < 34 + 40 or b[0] != 0x88 or (b[1] & 3) != 2 or b[32:34] != b'\x08\x00':
            continue
        p = b[34:]
        ihl = (p[0] & 15) * 4
        if p[9] != 6: continue
        t = ihl; sp = int.from_bytes(p[t:t+2], 'big')
        if sp != 8888: continue
        seq = int.from_bytes(p[t+4:t+8], 'big'); thl = (p[t+12] >> 4) * 4
        pay = p[t+thl:int.from_bytes(p[2:4], 'big')]
        if pay: out.append((seq, pay.hex()))
    return out

if __name__ == '__main__':
    F, k0, k1, outp = sys.argv[1], int(sys.argv[2]), int(sys.argv[3]), sys.argv[4]
    x = np.memmap(F, dtype=np.complex64, mode='r'); B = 1 << 21
    res = {}
    for k in range(k0, min(k1, len(x) // B)):
        FULL.clear()
        cap = Capture.from_iq(np.asarray(x[k*B:(k+1)*B]), 20e6, 2417e6, name=f"b{k}")
        A.analyze(cap, plugins=PL)
        for s, h in segs(FULL): res[s] = h
        print(k, len(FULL), len(res), flush=True)
        json.dump(res, open(outp, "w"))
    json.dump(res, open(outp, 'w'))
