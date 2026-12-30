"""BPSK frames: test interleaver hypotheses by LDPC parity-check satisfaction on hard decisions (bench)."""
import sys, os, gzip, json, numpy as np
sys.path.insert(0, '/Users/srikanth/Documents/modules/spectrum_intelligence/bench/walksnail_video')
sys.path.insert(0, os.path.dirname(os.path.abspath(__file__)))
from fe import *
from back import LDPC
from interleaver import load_P, tone_slot
from wsfe import link_frames
from scipy.sparse import csr_matrix
WV = '/Users/srikanth/Documents/modules/spectrum_intelligence/bench/walksnail_video/'
OR = '/Users/srikanth/Documents/modules/tmp/walksnail_oracle/decoder_tables.json.gz'

def frame_soft(d, sign=(-1, 1)):
    R = rows(d['y'], d['g'], d['cfo'])
    Hall, lab = frame_channels2(R)
    S = np.array([decode_pair(R, Hall, p, sign)[0] for p in range(25)])     # (25,2,1536)
    words = S[1:]; pairs = np.arange(24)
    words = words[pairs[:, None], ((5 >> (pairs % 3)) & 1)[:, None] ^ np.arange(2)]
    return words.reshape(4, 12*1536).real                                 # BPSK soft per bank (flat = row*1536+dc)

def graphs():
    g = {'wimax12': LDPC(WV + 'wimax_2304_0_5.alist')}
    d = json.load(gzip.open(OR, 'rt'))
    gr = d['mcs8']['graph']; rows_ = gr['rows']
    e = np.concatenate(rows_); c = np.repeat(np.arange(len(rows_)), [len(r) for r in rows_])
    H8 = csr_matrix((np.ones(len(e), np.uint8), (c, e)), shape=(gr['m'], gr['n']))
    synd8 = np.asarray(d['mcs8'].get('syndrome', [0]*gr['m']))
    return g, H8, synd8, d

def sat(H, target, bits):
    s = (H @ bits) % 2
    return float(np.mean(s == target))

if __name__ == '__main__':
    gs, H8, synd8, d = graphs()
    W = gs['wimax12']
    print('mcs8 graph n %d m %d; syndrome entries %d (shape %s)' % (H8.shape[1], H8.shape[0], len(np.ravel(synd8)), d['mcs8'].get('syndrome_shape')))
    soft = []
    for f in sys.argv[1:]:
        for dd in link_frames(f):
            if dd['pil'] > 0.85 and dd['snr'] > 9: soft.append(frame_soft(dd))
    print('frames', len(soft))
    P10 = np.asarray(load_P(OR, 'mcs10', 6, 40)); P8 = np.asarray(load_P(OR, 'mcs8', 4, 48))
    hyps = {'id': np.arange(768), 'P10': P10, 'P8': P8, 'iP10': np.argsort(P10), 'iP8': np.argsort(P8)}
    g = np.arange(18432); u, j = g // 768, g % 768
    res = []
    for hn, Pb in hyps.items():
        for off in range(96):
            t = u*768 + Pb[j]
            q = tone_slot(t, off); row, dc = q // 1536, 1535 - q % 1536
            flat = row*1536 + dc
            for pol in (1, -1):
                sc = []
                for sb in soft[:3]:
                    bits = ((pol*sb[0][flat]) < 0).astype(np.uint8).reshape(8, 2304)
                    sc.append(np.mean([sat(W.H, W.target, b) for b in bits]))
                res.append((np.mean(sc), hn, off, pol))
    res.sort(reverse=True)
    print('best WiMAX r1/2 hypotheses:', [(round(a, 3), b, c, p) for a, b, c, p in res[:8]], 'median', np.median([r[0] for r in res]).round(3))
