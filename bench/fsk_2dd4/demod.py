import numpy as np
from scipy import signal
F='/Users/srikanth/Downloads/tmp/tmp/D_20251006-142803/D_20251006-142803.sigmf-data'
x=np.fromfile(F,np.complex64); fs=61.44e6; fc=915e6
def chan(f0,t0,t1,dec=16):
    s=x[int(t0*fs):int(t1*fs)]; n=np.arange(len(s))
    s=s*np.exp(-2j*np.pi*(f0-fc)*n/fs)
    s=signal.resample_poly(s,1,dec)  # 3.84 MSps
    return s, fs/dec
for (t0,t1) in [(0.0253,0.0292),(0.0318,0.03255)]:
    s,f2=chan(922.66e6,t0,t1)
    b,a=signal.butter(5,300e3/(f2/2)); s=signal.lfilter(b,a,s)
    fm=np.angle(s[1:]*np.conj(s[:-1]))*f2/(2*np.pi)
    e=np.abs(s); on=e>0.5*np.median(e[e>np.percentile(e,70)])
    idx=np.where(on)[0]; print('burst',t0, 'on from',idx[0]/f2*1e3+t0*1e3,'to',idx[-1]/f2*1e3+t0*1e3,'ms')
    f=fm[idx[0]+20:idx[-1]-20]
    print(' mean freq offset %.1f kHz, p5/p95 %.1f/%.1f kHz'%(f.mean()/1e3,np.percentile(f,5)/1e3,np.percentile(f,95)/1e3))
    h,ed=np.histogram(f/1e3,bins=40); print(' hist',list(zip(np.round(ed[:-1]).astype(int),h)))
    np.save(f'/private/tmp/claude-501/s/228721547976/scratchpad/d1428/an/fm_{int(t0*1e4)}.npy',fm[idx[0]:idx[-1]])
