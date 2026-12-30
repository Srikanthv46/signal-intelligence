import numpy as np
D='/private/tmp/claude-501/s/228721547976/scratchpad/d1428/an/'
f2=3.84e6
def slice_(fn,c=12e3):
    d=np.load(D+fn)-c
    tr=np.where(np.diff(np.sign(d))!=0)[0]
    best=(0,0)
    for R in np.arange(60e3,68e3,2):
        m=abs(np.exp(2j*np.pi*tr/f2*R).mean())
        if m>best[1]: best=(R,m)
    R=best[0]; sps=f2/R
    ph=np.angle(np.exp(2j*np.pi*tr/f2*R).mean())
    t0=(-ph/(2*np.pi))*sps+sps/2
    while t0<0: t0+=sps
    # integrate-and-dump around each centre (half bit)
    n=int((len(d)-t0-sps/2)/sps)
    v=np.array([d[int(t0+k*sps-sps/4):int(t0+k*sps+sps/4)+1].mean() for k in range(n)])
    return (v>0).astype(np.uint8), R, v
for fn in ['fm_253.npy','fm_318.npy']:
    b,R,v=slice_(fn)
    s=''.join(map(str,b)); print(fn,'rate %.0f'%R,'nbits',len(b))
    for i in range(0,len(s),96): print(s[i:i+96])
    for pat,name in [('0010110111010100','2DD4'),('1101001000101011','~2DD4')]:
        k=s.find(pat); print(name,'at',k)
    np.save(D+'b64_'+fn,b)
