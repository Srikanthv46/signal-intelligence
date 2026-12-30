"""Brute-force the 300 kb/s FSK packet layout (bench 2026-12-23): offset after the 16-bit sync, bit order, whitening
(PN9 variants, LFSR taps/seeds), inversion; scored by ExpressLRS CRC seeds agreeing across packets."""
import json,sys,itertools,numpy as np
from collections import Counter
sys.path.insert(0,'.')
from spectrum_intel.receivers.rc_link import elrs as E
pk=[json.loads(l) for l in open(sys.argv[1])]
pk=[p for p in pk if p['pre_bits']>=15 and p['after'] and p['after'].startswith('1110000001000111')]
def lfsr_bits(n, taps, seed, nbits=9, out_lsb=True, shift_right=True):
    st=seed; out=[]
    for _ in range(n):
        out.append(st&1 if out_lsb else (st>>(nbits-1))&1)
        fb=0
        for t in taps: fb^=(st>>t)&1
        st=((st>>1)|(fb<<(nbits-1))) if shift_right else (((st<<1)|fb)&((1<<nbits)-1))
    return np.array(out,np.uint8)
whites={'none':np.zeros(200,np.uint8)}
for seed in (0x1FF,0x100,0x0FF,0x001):
    for taps in ((0,5),(0,4),(8,4),(8,3)):
        for ol in (True,False):
            for sr in (True,False):
                whites[f'{seed:x}{taps}{int(ol)}{int(sr)}']=lfsr_bits(200,taps,seed,9,ol,sr)
res=[]
for off in range(0,3):
  for ln in (13,8,15):
    for wname,w in whites.items():
      for inv in (0,1):
        for lsb in (0,1):
          c=Counter(); n=0
          for p in pk:
            s=np.array([int(ch) for ch in p['after'][16+off:16+off+8*ln]],np.uint8)
            if len(s)<8*ln: continue
            s=s^inv^w[:8*ln]
            B=s.reshape(-1,8)
            if lsb: B=B[:,::-1]
            b=bytes(np.packbits(B,axis=1).ravel())
            for L in ((13,8) if ln==15 else (ln,)):
                ci=E.crc_init(b[:L])
                if ci: c[(L,ci[0]>>8)]+=1
            n+=1
          if c:
            top=c.most_common(1)[0]
            res.append((top[1],off,ln,wname,inv,lsb,top[0],n))
res.sort(reverse=True)
for r in res[:10]: print(r)
