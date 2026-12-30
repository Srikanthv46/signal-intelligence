"""Find FSK bursts in 902-930 MHz, demodulate, find sync 2DD4, decode Si44xx/SiK-style frame + CRC."""
import numpy as np, sys, glob, os
from scipy import signal
fs=61.44e6; fc=915e6
def crc16(data,poly=0x8005,init=0):
    c=init
    for x in data:
        c^=x<<8
        for _ in range(8): c=((c<<1)^poly)&0xFFFF if c&0x8000 else (c<<1)&0xFFFF
    return c
def bursts(x):
    nf=2048; hop=1024
    f,t,Z=signal.stft(x,fs,nperseg=nf,noverlap=nf-hop,return_onesided=False)
    f=np.fft.fftshift(f); Z=np.fft.fftshift(np.abs(Z)**2,0)
    fa=f+fc; sel=(fa>902e6)&(fa<930e6)
    P=10*np.log10(Z[sel]+1e-9); fa=fa[sel]
    fl=np.median(P,1,keepdims=True)
    hot=(P-fl)>15
    out=[]
    # per time column, cluster hot bins
    from scipy import ndimage
    lab,n=ndimage.label(hot)
    for i,sl in enumerate(ndimage.find_objects(lab)):
        fi,ti=sl
        if ti.stop-ti.start<3: continue
        bw=(fi.stop-fi.start)*fs/nf
        if bw>600e3: continue
        sub=P[sl]*(lab[sl]==i+1)
        fcen=fa[fi][np.argmax(sub.max(1))]
        out.append((t[ti.start],t[ti.stop-1],fcen,bw,(P[sl]-fl[fi]).max()))
    return out
def decode(x,f0,t0,t1):
    a=max(0,int((t0-2e-4)*fs)); b=min(len(x),int((t1+2e-4)*fs))
    s=x[a:b]*np.exp(-2j*np.pi*(f0-fc)*np.arange(a,b)/fs)
    s=signal.resample_poly(s,1,16); f2=fs/16
    bb,aa=signal.butter(5,250e3/(f2/2)); s=signal.lfilter(bb,aa,s)
    e=np.abs(s); thr=0.5*np.percentile(e,95); on=np.where(e>thr)[0]
    s=s[on[0]:on[-1]]
    fm=np.angle(s[1:]*np.conj(s[:-1]))*f2/(2*np.pi)
    lo,hi=np.percentile(fm,[10,90]); c=(lo+hi)/2; d=fm-c
    tr=np.where(np.diff(np.sign(d))!=0)[0]
    best=(0,0)
    for R in np.arange(30e3,260e3,20):
        m=abs(np.exp(2j*np.pi*tr/f2*R).mean())
        if m>best[1]+0.02: best=(R,m)   # prefer lowest rate
    R=best[0]
    for R2 in np.arange(R-300,R+300,2):
        m=abs(np.exp(2j*np.pi*tr/f2*R2).mean())
        if m>best[1]: best=(R2,m)
    R=best[0]; sps=f2/R; ph=np.angle(np.exp(2j*np.pi*tr/f2*R).mean())
    t0s=(-ph/(2*np.pi))*sps+sps/2
    while t0s<sps/4: t0s+=sps
    n=int((len(d)-t0s-sps/2)/sps)
    v=np.array([d[int(t0s+k*sps-sps/4):int(t0s+k*sps+sps/4)+1].mean() for k in range(n)])
    bits=''.join('1' if q>0 else '0' for q in v)
    res=dict(rate=R,center=f0+c,dev=(hi-lo)/2,nbits=n)
    k=bits.find('0010110111010100')
    res['sync_at']=k
    if k>=0:
        pre=bits[:k]; res['preamble']=len(pre)-len(pre.lstrip('0').lstrip('1')) if False else len(pre)
        rest=bits[k+16:]; by=bytes(int(rest[i:i+8],2) for i in range(0,len(rest)//8*8,8))
        res['bytes']=by.hex(' ')
        res['crc']=[n_ for n_ in range(3,len(by)-1) if crc16(by[:n_])==int.from_bytes(by[n_:n_+2],'big')]
    return res
for F in sys.argv[1:]:
    x=np.fromfile(F,np.complex64)
    print('==',os.path.basename(F))
    for (t0,t1,f0,bw,snr) in sorted(bursts(x)):
        r=decode(x,f0,t0,t1)
        print(f' t={t0*1e3:6.2f}-{t1*1e3:6.2f}ms f={r["center"]/1e6:9.4f} bw~{bw/1e3:4.0f}k snr~{snr:4.1f} rate={r["rate"]/1e3:6.2f}k dev={r["dev"]/1e3:5.1f}k nbits={r["nbits"]} sync@{r["sync_at"]}', r.get('bytes',''), 'CRC_OK_len' if r.get('crc') else '', r.get('crc',''))
