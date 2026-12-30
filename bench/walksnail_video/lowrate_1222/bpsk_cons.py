import sys, numpy as np
sys.path.insert(0, os.path.dirname(os.path.abspath(__file__)))
from bpsk_hyp import *
gs, H8, synd8, d = graphs()
soft = []
for f in sys.argv[1:]:
    for dd in link_frames(f):
        if dd['pil'] > 0.85 and dd['snr'] > 9: soft.append(frame_soft(dd))
soft = np.array(soft); print('frames', len(soft))
HARD = (soft < 0).astype(np.uint8)          # (F, 4, 18432)
P10 = np.asarray(load_P(OR, 'mcs10', 6, 40)); P8 = np.asarray(load_P(OR, 'mcs8', 4, 48))
hyps = {'id': np.arange(768), 'P10': P10, 'P8': P8, 'iP10': np.argsort(P10), 'iP8': np.argsort(P8)}
g = np.arange(18432); u, j = g // 768, g % 768
Hs = {'wimax12': gs['wimax12'].H, 'mcs8': H8}
res = []
for hn, Pb in hyps.items():
    for off in range(96):
        q = tone_slot(u*768 + Pb[j], off); flat = (q // 1536)*1536 + 1535 - q % 1536
        for gn, H in Hs.items():
            bits = HARD[:, :, flat].reshape(-1, 2304).T                 # 2304 x (F*4*8)
            s = (H @ bits) % 2                                           # m x (F*32)
            s = s.reshape(H.shape[0], len(soft), 32)
            agree = np.mean(s[:, 1:, :] == s[:, :1, :])
            res.append((agree, hn, off, gn))
res.sort(reverse=True)
print([(round(a, 3), b, c, gg) for a, b, c, gg in res[:8]], 'median', round(float(np.median([r[0] for r in res])), 3))
# also the trivial layout: codewords = consecutive tones in natural row order
for gn, H in Hs.items():
    bits = HARD.reshape(len(soft), -1)[:, :73728].reshape(-1, 2304).T
    s = ((H @ bits) % 2).reshape(H.shape[0], len(soft), 32)
    print('natural order', gn, round(float(np.mean(s[:, 1:, :] == s[:, :1, :])), 3))
