import numpy as np, frontend as fe
from cells import DATALINK
pm = fe.pilot_mask(900, 0)
for name, excl in (('empty+dl', np.concatenate([fe.EMPTY, DATALINK])), ('empty', fe.EMPTY), ('empty+dl+notch', np.concatenate([fe.EMPTY, DATALINK, np.arange(-85, -68)]))):
    ex = np.isin(fe.KS, excl)
    c = (~pm & ~ex[None, :]).sum(1)
    print(name, 'cells per symbol by phase', c[:4])
    for f0 in (211,):
        for first in range(14, 22):
            cs = np.cumsum(c[f0 + first:])
            hit = np.where(cs == 334180)[0]
            if len(hit): print('   start +%d, %d symbols -> exact' % (first, hit[0] + 1))
