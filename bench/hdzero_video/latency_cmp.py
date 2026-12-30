# latency_cmp.py A B: pictures of two latency_bench.py runs, byte for byte
import glob, os, sys, numpy as np
a, b = sys.argv[1], sys.argv[2]
na = {os.path.basename(f) for f in glob.glob(a + '/*.npy')}; nb = {os.path.basename(f) for f in glob.glob(b + '/*.npy')}
same = sum(np.array_equal(np.load(f'{a}/{n}'), np.load(f'{b}/{n}')) for n in na & nb)
print(f'pictures {len(na)} vs {len(nb)}; identical {same}/{len(na | nb)}; only in A {len(na - nb)}, only in B {len(nb - na)}')
