"""Guided FSK raster search alone at low SNR (UID known), bench 2026-12-23: how weak can a packet be once the link's
sync word is known? python guided_test.py <capture> levels..."""
import sys, json, numpy as np, scipy.fft as sfft
sys.path.insert(0, '.')
import awgn as A, gt as GT
from spectrum_intel.core.emission import Emission
from spectrum_intel.receivers.rc_link import detector as D
path = sys.argv[1]
x, _, fc = GT.load(path)
cap = path.split('/')[-2]
gtp = [json.loads(l) for l in open('gt_packets.jsonl')]
pk = [p for p in gtp if p['capture'] == cap and p['verified']]
sn = A.packet_power(x, fc, pk)
S = np.array([s[0] for s in sn]); N0 = np.median([s[1] for s in sn]); bwf = 600e3 / GT.FOUT
rng = np.random.default_rng(2)
seed = Emission(family='rc_fhss', label='elrs_gfsk', start_us=0, end_us=1, f_lo_mhz=0, f_hi_mhz=0, center_mhz=0,
                snr_db=0, confidence=0.9, features={}, decoded=dict(phy='FSK 2.4 GHz (LR1121)', uid4=0x23, uid5=0xF0))
for rho in (0.6, 0.4, 0.3):
    D.FSK_GUIDED_RHO = rho
    for lev in [float(v) for v in sys.argv[2:]]:
        n_add = max(np.median(S) / (10 ** (lev / 10) * bwf) - N0, 0)
        w = (rng.standard_normal(len(x)) + 1j * rng.standard_normal(len(x))) * np.sqrt(n_add * A.FS / GT.FOUT / 2)
        xn = (x + w).astype(np.complex64)
        X = sfft.fft(xn, workers=-1)
        import time; t = time.time()
        new, _ = D._elrs_fsk_guided(X, A.FS, fc, [seed])
        dt = time.time() - t
        em = [dict(t0=e.start_us, t1=e.end_us, f=e.center_mhz, payload=e.decoded['payload_hex'], role=None) for e in new]
        sc = A.score(pk, em)
        snr = 10 * np.log10(S / ((N0 + n_add) * bwf))
        ok = [(round(q, 1), r['dec']) for q, r in zip(snr, sc)]
        bins = {}
        for q, d in ok:
            b = int(np.floor(q / 3) * 3); bins.setdefault(b, [0, 0]); bins[b][0] += 1; bins[b][1] += d
        print('rho', rho, 'level', lev, f'{dt:.2f}s', 'decoded', sum(d for _, d in ok), '/', len(ok), 'extra', len(new) - sum(r['dec'] for r in sc),
              {k: f"{v[1]}/{v[0]}" for k, v in sorted(bins.items())}, flush=True)
