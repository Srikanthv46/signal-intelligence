"""Walksnail frame finder for links that change channel (10 MHz grid) inside a capture (bench, 12-22 data)."""
import sys, os, numpy as np
sys.path.insert(0, '/Users/srikanth/Documents/modules/spectrum_intelligence/bench/walksnail_video')
sys.path.insert(0, os.path.dirname(os.path.abspath(__file__)))
from fe import *
from survey import find_frames, pilot_coh, cp_snr

def frame_band(x, fs, fc, g, fs2=FS2):
    """Occupied-band centre of the frame body (native samples)."""
    t0 = int(g/fs2*fs); t1 = min(int((g+50*L)/fs2*fs), len(x))
    seg = x[t0:t1]; n = 8192; m = len(seg)//n
    if m < 2: return None
    P = np.mean(abs(np.fft.fftshift(np.fft.fft(seg[:m*n].reshape(m, n)*np.hanning(n), axis=1), axes=1))**2, 0)
    fa = fc + (np.arange(n)-n/2)*fs/n
    k = np.convolve(10*np.log10(P), np.ones(41)/41, 'same'); fl = np.percentile(k, 20)
    on = np.flatnonzero(k > fl + 4)
    if len(on) == 0: return None
    runs = np.split(on, np.flatnonzero(np.diff(on) > 20)+1); rr = max(runs, key=len)
    return (fa[rr[0]] + fa[rr[-1]])/2, fa[rr[-1]] - fa[rr[0]]

def link_frames(path, grid=10e6, min_snr=0.0, kspan=10):
    """Yield (channel_hz, y, g, cfo, cp_snr, pilot_coh) per frame. y is the 22.4 MSps baseband at channel_hz."""
    x, fs, fc = load(path)
    # coarse: baseband at LO, find training anywhere in +-11 MHz windows centred on grid channels inside the capture
    chans = [float(v)*1e6 for v in os.environ['WS_CH'].split(',')] if os.environ.get('WS_CH') else [c for c in np.arange(np.ceil((fc-fs/2+9.5e6)/grid)*grid, fc+fs/2-9.5e6+1, grid)]
    seen = []
    out = []
    for ch in chans:
        y = baseband(x, fs, ch - fc)
        for g0, c, a in find_frames(y, 0.45):
            t = g0/FS2
            g, _ = refine(y, g0)
            rho, snr = cp_snr(y, g)
            if snr < min_snr: continue
            fb = frame_band(x, fs, fc, g)
            if fb is None or abs(fb[0] - ch) > 2.5e6 or fb[1] < 15e6: continue   # this frame belongs to another channel
            if any(abs(t - s) < 2e-3 for s in seen): continue
            best = None
            for k in range(-kspan, kspan+1):
                cc = c + k*FS2/1024
                R = rows(y, g, cc)
                if R is None: break
                pc = pilot_coh(R)
                if best is None or pc > best[0]: best = (pc, cc)
            if best is None: continue
            seen.append(t)
            out.append(dict(ch=ch, y=y, g=g, cfo=best[1], snr=snr, pil=best[0], t=t))
    return sorted(out, key=lambda d: d['t'])

if __name__ == '__main__':
    for f in sys.argv[1:]:
        fr = link_frames(f)
        print(f.split('/')[-2][-10:], ' '.join('[t%.1fms ch%.0f %+.1fdB pil%.2f cfo%+.0f]' % (d['t']*1e3, d['ch']/1e6, d['snr'], d['pil'], d['cfo']) for d in fr), flush=True)
