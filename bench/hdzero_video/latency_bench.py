"""HDZero C++ live decoder latency benchmark (exact speed-ups: compare two runs with latency_cmp.py A B).
usage: bench.py OUTDIR   -> OUTDIR/<name>.npy pictures, OUTDIR/times.json, stage times in OUTDIR/prof.txt (HDZ_PROF)"""
import glob, json, os, sys, time
import numpy as np
sys.path.insert(0, '/Users/srikanth/Documents/modules/spectrum_intelligence/bench/hdzero_video')
from live import CppDecoder
out = sys.argv[1]; os.makedirs(out, exist_ok=True)
CS = '/Users/srikanth/Documents/modules/ext/hdz_scratch/run2/cs16'
TD = '/Users/srikanth/Documents/modules/spectrum_intelligence/testdata/live/LIVE_HDZERO_5658MHz/LIVE_HDZERO_5658MHz.sigmf-data'
times = {}
def run(dec, name, x, fs, fc):
    t = time.perf_counter(); fr = dec.process(x, fs, fc); dt = time.perf_counter() - t
    times[name] = round(dt * 1000, 1)
    if fr is not None:
        np.save(f'{out}/{name}.npy', fr.rgb)
    print(name, times[name], 'ms', 'picture' if fr is not None else 'none', flush=True)
dec, why = CppDecoder.load(5652e6 + 6.0435e6); assert dec, why
for f in sorted(glob.glob(CS + '/*.cs16')):
    x = np.fromfile(f, '<i2').astype(np.float32).view(np.complex64)
    run(dec, os.path.basename(f)[:-5], x, 40e6, 5652e6)
m = json.load(open(TD[:-5] + '-meta')); fs = m['global']['core:sample_rate']; fc = m['captures'][0]['core:frequency']
dec2, why = CppDecoder.load(5658.0435e6)
x = np.fromfile(TD, '<i2').astype(np.float32).view(np.complex64)
if dec2: run(dec2, 'testdata_LIVE_HDZERO_5658MHz', x, fs, fc)
json.dump(times, open(f'{out}/times.json', 'w'), indent=1)
v = [t for k, t in times.items() if os.path.exists(f'{out}/{k}.npy')]
print(f'pictures {len(v)}/{len(times)}  mean {np.mean(v):.0f} ms  median {np.median(v):.0f}  max {max(v):.0f}')
