"""Per frame: channel, SNR, pilot lock, modulation statistics (BPSK z^2, QPSK/16Q z^4, 64Q grid) (bench)."""
import sys, os, glob, json, numpy as np
sys.path.insert(0, '/Users/srikanth/Documents/modules/spectrum_intelligence/bench/walksnail_video')
sys.path.insert(0, os.path.dirname(os.path.abspath(__file__)))
from fe import *
from wsfe import link_frames
def stats(z):
    z = z/np.sqrt(np.mean(abs(z)**2))
    c2 = np.sum(z**2); c4 = np.sum(z**4)
    return abs(c2)/np.sum(abs(z)**2), abs(c4)/np.sum(abs(z)**4), np.degrees(np.angle(c4)), float(grid_lock(z))
def classify(f):
    out = []
    for d in link_frames(f):
        if d['pil'] < 0.6: out.append(dict(t=d['t'], ch=d['ch'], snr=d['snr'], pil=d['pil'])); continue
        R = rows(d['y'], d['g'], d['cfo'])
        Hall, lab = frame_channels2(R)
        best = None
        for s in ((-1, 1), (1, -1)):
            S = np.array([decode_pair(R, Hall, p, s)[0] for p in range(1, 25) if p != 18]).ravel()
            st = stats(S)
            if best is None or st[0] + st[1] > best[1][0] + best[1][1]: best = (s, st)
        Slab = np.array([decode_pair(R, Hall, p, (-1, 1) if lab[2*p][0] == 0 else (1, -1))[0] for p in range(1, 25)]).ravel()
        out.append(dict(t=d['t'], ch=d['ch'], snr=d['snr'], pil=d['pil'], sign=best[0], c2=best[1][0], c4=best[1][1], a4=best[1][2], g64=best[1][3], g64lab=float(grid_lock(Slab))))
    return out
if __name__ == '__main__':
    B = '/Users/srikanth/Documents/modules/signal-vault/signal-vault-data/captures/2026-12-22/pluto/'
    fs_ = sorted(glob.glob(B + '*/*/*.sigmf-data'), key=lambda p: os.path.basename(os.path.dirname(p))[-17:])
    step = int(sys.argv[1]); res = {}
    for f in fs_[::step]:
        name = os.path.basename(os.path.dirname(f)); lo = os.path.basename(os.path.dirname(os.path.dirname(f)))[:7]
        fr = classify(f); res[name] = dict(lo=lo, gain=('60' if '60dB' in f else '40'), frames=fr)
        print(name[-10:], lo, res[name]['gain'], ' '.join(('[ch%.0f %+.0fdB pil%.2f]' % (r['ch']/1e6, r['snr'], r['pil'])) if 'c2' not in r else
              '[ch%.0f %+.0fdB c2 %.2f c4 %.2f@%+.0f g64 %.2f/%.2f]' % (r['ch']/1e6, r['snr'], r['c2'], r['c4'], r['a4'], r['g64'], r['g64lab']) for r in fr), flush=True)
        json.dump(res, open('classify_%d.json' % step, 'w'))
