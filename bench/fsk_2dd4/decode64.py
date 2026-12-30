import numpy as np, sys, itertools
from scipy import signal
fs=61.44e6; fc=915e6
def crc16(data,poly=0x8005,init=0):
    c=init
    for x in data:
        c^=x<<8
        for _ in range(8): c=((c<<1)^poly)&0xFFFF if c&0x8000 else (c<<1)&0xFFFF
    return c
def demod(x,f0,t0,t1,dec=16):
    a=max(0,int((t0-2e-4)*fs)); b=min(len(x),int((t1+2e-4)*fs))
    s=x[a:b]*np.exp(-2j*np.pi*(f0-fc)*np.arange(a,b)/fs)
    s=signal.resample_poly(s,1,dec); f2=fs/dec
    bb,aa=signal.butter(5,150e3/(f2/2)); s=signal.filtfilt(bb,aa,s)
    e=np.abs(s); on=np.where(e>0.5*np.percentile(e,95))[0]; s=s[on[0]:on[-1]]
    fm=np.angle(s[1:]*np.conj(s[:-1]))*f2/(2*np.pi)
    return fm,f2
def slice_bits(fm,f2,R0=64e3):
    lo,hi=np.percentile(fm,[10,90]); c=(lo+hi)/2; d=fm-c
    tr=np.where(np.diff(np.sign(d))!=0)[0]
    best=(R0,0)
    for R in np.arange(R0-400,R0+400,1):
        m=abs(np.exp(2j*np.pi*tr/f2*R).mean())
        if m>best[1]: best=(R,m)
    R=best[0]; sps=f2/R; ph=np.angle(np.exp(2j*np.pi*tr/f2*R).mean())
    t=(-ph/(2*np.pi))*sps+sps/2
    while t<sps/2: t+=sps
    # simple early-late tracking on transitions
    v=[]; 
    while t+sps/2<len(d):
        v.append(d[int(round(t-sps/4)):int(round(t+sps/4))+1].mean())
        # nudge toward nearest transition at half-bit
        k=int(round(t+sps/2))
        if 1<k<len(d)-1 and np.sign(d[k-1])!=np.sign(d[k+1]):
            tz=[i for i in range(k-int(sps/4),k+int(sps/4)) if 0<i<len(d) and np.sign(d[i-1])!=np.sign(d[i])]
            if tz: t+=0.1*(tz[0]-(t+sps/2))
        t+=sps
    v=np.array(v); return ''.join('1' if q>0 else '0' for q in v), R, c, (hi-lo)/2, v
def frame(bits,v=None):
    k=bits.find('0010110111010100')
    if k<0: return None
    rest=bits[k+16:]; by=bytes(int(rest[i:i+8],2) for i in range(0,len(rest)//8*8,8))
    out=dict(pre=k,bytes=by)
    L=by[2] if len(by)>2 else 0
    out['crc_len']=[n for n in range(3,len(by)-1) if crc16(by[:n])==int.from_bytes(by[n:n+2],'little')]
    if not out['crc_len'] and v is not None:
        # try fixing up to 2 weakest bits within the expected frame (hdr+len+L+? )
        vv=np.abs(v[k+16:k+16+len(by)*8]); weak=np.argsort(vv)[:12]
        for nflip in (1,2):
            for comb in itertools.combinations(weak,nflip):
                bl=list(rest[:len(by)*8])
                for i in comb: bl[i]='1' if bl[i]=='0' else '0'
                b2=bytes(int(''.join(bl[i:i+8]),2) for i in range(0,len(bl),8))
                hit=[n for n in range(3,len(b2)-1) if crc16(b2[:n])==int.from_bytes(b2[n:n+2],'little')]
                if hit: out['fixed']=(comb,b2.hex(' '),hit); return out
    return out
if __name__=='__main__':
    B='/Users/srikanth/Downloads/tmp/tmp/'
    jobs=[('D_20251006-142803',922.64e6,[(25.56,28.93),(32.06,32.54)]),
          ('D_20251006-142804',925.64e6,[(26.27,29.06),(30.62,32.54)]),
          ('D_20251006-142807',917.36e6,[(3.58,6.88),(10.19,12.91),(14.47,17.34)])]
    for n,f0,ts in jobs:
        x=np.fromfile(f'{B}{n}/{n}.sigmf-data',np.complex64)
        for a,b in ts:
            fm,f2=demod(x,f0,a*1e-3,b*1e-3)
            bits,R,c,dev,v=slice_bits(fm,f2)
            fr=frame(bits,v)
            print(n[-6:],f'{a:6.2f}ms f={(f0+c)/1e6:.4f} R={R:.0f} dev={dev/1e3:.1f}k nbits={len(bits)}',
                  'no sync' if not fr else f"pre={fr['pre']} {fr['bytes'].hex(' ')} crc@{fr['crc_len']} fixed={fr.get('fixed')}")
