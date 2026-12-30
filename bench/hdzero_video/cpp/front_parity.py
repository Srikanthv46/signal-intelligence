"""Parity check: C++ front end (front_parity) against Python live.to_27msps + tracking.demod_iq.

  .venv/bin/python bench/hdzero_video/cpp/front_parity.py [--n 8] [--reps 3] [capture.sigmf-data ...]

Per file: starts / p0 equal, y27 bit-exact fraction, max |dZ|, cells whose 16-QAM decision differs (LV on I and Q,
all cells), max relative |dH|, C++ timings. Python outputs go to a temporary directory that is deleted afterwards.
"""
import argparse
import glob
import json
import os
import subprocess
import sys
import tempfile
import time

import numpy as np

HERE = os.path.dirname(os.path.abspath(__file__))
sys.path.insert(0, os.path.dirname(HERE))
import live        # noqa: E402
import tracking    # noqa: E402

FS = 61.44e6
OFF = 6.0435e6
LV = np.array([-0.717, -0.330, 0.333, 0.725])
DEFAULT_GLOB = os.path.join(HERE, '..', '..', '..', 'signal-vault-data', 'captures', '2026-12-09', 'pluto',
                            '5652MHz_HDZERO_Height0m_Distance0m_ControllerDist0m_Gain40dB_BW61.44MHz', '*',
                            '*-Ch0.sigmf-data')


def dec(Z):
    return (np.argmin(np.abs(Z.real[..., None] - LV), -1), np.argmin(np.abs(Z.imag[..., None] - LV), -1))


def main():
    ap = argparse.ArgumentParser()
    ap.add_argument('files', nargs='*')
    ap.add_argument('--n', type=int, default=8)
    ap.add_argument('--reps', type=int, default=3)
    ap.add_argument('--tool', default=os.path.join(HERE, 'build', 'front_parity'))
    a = ap.parse_args()
    files = a.files or sorted(glob.glob(DEFAULT_GLOB))
    if not a.files and a.n < len(files):                     # spread over the session
        files = [files[int(i)] for i in np.linspace(0, len(files) - 1, a.n)]
    rows = []
    with tempfile.TemporaryDirectory() as tmp:
        for f in files:
            name = os.path.basename(f).replace('-Ch0.sigmf-data', '')
            x = np.fromfile(f, '<i2').astype(np.float32).view(np.complex64)
            t0 = time.perf_counter()
            y = live.to_27msps(x, FS, OFF)
            t1 = time.perf_counter()
            try:
                Z, starts, p0, hm, H = tracking.demod_iq(y)
                pok = True
            except Exception as e:                            # no link / no timing
                pok, Z, H, starts, p0 = False, None, None, [], -1
                print(name, 'python raised', repr(e))
            t2 = time.perf_counter()
            np.save(os.path.join(tmp, 'y27.npy'), y)
            if pok:
                np.save(os.path.join(tmp, 'Z.npy'), Z)
                np.save(os.path.join(tmp, 'H.npy'), H)
            subprocess.run([a.tool, f, repr(FS), repr(OFF), tmp, str(a.reps)], check=True, capture_output=True)
            m = json.load(open(os.path.join(tmp, 'meta.json')))
            yc = np.fromfile(os.path.join(tmp, 'y27.c64'), np.complex64)
            r = dict(file=name, py_s=round(t2 - t0, 2), py_to27_s=round(t1 - t0, 2), ms_to27=m['ms_to27'],
                     ms_demod=m['ms_demod'], ms_demod_api=m['ms_demod_api'])
            r['y27_len_eq'] = len(yc) == len(y)
            r['y27_bit_diff'] = int(np.sum(yc.view(np.uint64) != y.view(np.uint64))) if r['y27_len_eq'] else -1
            r['ok_eq'] = bool(m['ok']) == pok
            if pok and m['ok']:
                nsym = m['nsym']
                Zc = np.fromfile(os.path.join(tmp, 'Z.c128'), np.complex128).reshape(nsym, -1)
                Hc = np.fromfile(os.path.join(tmp, 'H.c128'), np.complex128).reshape(nsym, -1)
                r['nsym'] = (nsym, Z.shape[0])
                r['starts_eq'] = list(m['starts']) == [int(s) for s in starts]
                r['p0_eq'] = m['p0'] == int(p0)
                if Zc.shape == Z.shape:
                    Ic, Qc = dec(Zc); Ip, Qp = dec(Z)
                    nd = int(np.sum((Ic != Ip) | (Qc != Qp)))
                    r['cells'] = Z.size
                    r['dec_diff'] = nd
                    r['maxdZ'] = float(np.max(np.abs(Zc - Z)))
                    r['maxrelH'] = float(np.max(np.abs(Hc - H) / np.maximum(np.abs(H), 1e-30)))
                    r['Z_bit_eq_frac'] = float(np.mean(Zc == Z))
                    # float32 API output: decisions of Z rounded to complex64
                    I3, Q3 = dec(Zc.astype(np.complex64))
                    r['dec_diff_f32'] = int(np.sum((I3 != Ip) | (Q3 != Qp)))
            rows.append(r)
            print(json.dumps(r), flush=True)
    print('\nfile                         starts p0  y27 bit-diff  max|dZ|    dec diff (f64/f32)  max rel|dH|  C++ ms (to27 + demod)')
    for r in rows:
        print(f"{r['file']:28s} {str(r.get('starts_eq')):6s} {str(r.get('p0_eq')):5s} {r['y27_bit_diff']:8d}    "
              f"{r.get('maxdZ', float('nan')):.2e}   {r.get('dec_diff', -1):4d} / {r.get('dec_diff_f32', -1):<4d} of {r.get('cells', 0):7d}"
              f"   {r.get('maxrelH', float('nan')):.2e}   {r['ms_to27']:.1f} + {r['ms_demod']:.1f}  (Python {r['py_s']:.2f} s)")


if __name__ == '__main__':
    main()
