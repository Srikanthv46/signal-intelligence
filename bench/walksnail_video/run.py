"""IQ snapshot -> HEVC bytes (bench). Oracle gather table optional (scratchpad only, not redistributed)."""
import os, sys, glob, gzip, json, numpy as np
sys.path.insert(0, os.path.dirname(os.path.abspath(__file__)))
from fe import *
from back import *
HERE = os.path.dirname(os.path.abspath(__file__)) + "/"
OR = os.environ.get("WALKSNAIL_ORACLE_DIR", os.path.join(HERE, "../../../tmp/walksnail_oracle")) + "/"   # reference gather table: oracle only, never committed
ldpc = LDPC(HERE + "wimax_2304_0_5.alist")   # MIT, William Myers 2018 (LICENSE-wimax-ldpc-lib)
SCR = scrambler()

def frame_symbols(R):
    Hall, lab = frame_channels(R)
    out = []; sg = []
    for p in range(25):
        ab, data, s, M = decode_pair(R, Hall, p)
        out.append(ab); sg.append(s)
    return np.array(out), sg           # (25, 2, 1536)

def frame_llr(S):
    words = S[1:]                                          # payload pairs 0..23
    pairs = np.arange(24)
    words = words[pairs[:, None], ((5 >> (pairs % 3)) & 1)[:, None] ^ np.arange(2)]   # [mh] row swap
    words = words.reshape(4, 12, 1536)
    # per-carrier noise from decisions over the frame
    w = words/np.sqrt(np.mean(abs(words)**2))
    dec = LV[np.argmin(abs(w.real[..., None]-LV), -1)] + 1j*LV[np.argmin(abs(w.imag[..., None]-LV), -1)]
    nv = np.mean(abs(w-dec)**2, axis=(0, 1))/2
    llr = llr64(w, np.maximum(nv, 1e-3)[None, None, :])
    return llr*np.array([1, -1, -1, -1, -1, -1])              # [mh] polarity

def banks(llr, gather):
    L = llr.reshape(4, 110592)[:, gather].reshape(4, 48, 2304)
    out = np.zeros((4, 48, 1152), np.uint8); ok = np.zeros((4, 48), bool); its = []
    for b in range(4):
        for w in range(48):
            hard, it, good = ldpc.decode(L[b, w])
            out[b, w] = hard[:1152]; ok[b, w] = good; its.append(it)
    return out, ok, its

def records(words):
    serial = np.roll(words.reshape(4, 48, 12, 96), -1, axis=-1)          # [mh] 96-bit chunk rotation
    bits = np.roll(serial.reshape(4, 48, 1152), -28, axis=1).reshape(4, 48*1152)   # [mh] -28 words
    bits = bits ^ SCR[(5097 + np.arange(48*1152)) % 32767]               # [mh] scrambler phase
    return np.packbits(bits, axis=-1).reshape(4, 24, 288)

if __name__ == "__main__":
    D = "/Users/srikanth/Documents/modules/spectrum_intelligence/signal-vault-data/captures/2026-12-09/pluto/SWEEP_2bands_5150-5850MHz_WALKSNAIL_Height0m_Distance0m_ControllerDist0m_Gain40dB_BW61.44MHz"
    f = sorted(glob.glob(D + "/*/*.sigmf-data"))[int(sys.argv[1])]
    gather = np.asarray(json.load(gzip.open(OR + "decoder_tables.json.gz", "rt"))["mcs10"]["map"])
    x, fs, fc = load(f); y = baseband(x, fs, 5805.0e6 + 32950 - fc)
    for g0, c in frames(y):
        g, _ = refine(y, g0); R = rows(y, g, c)
        if R is None: continue
        S, sg = frame_symbols(R)
        llr = frame_llr(S)
        words, ok, its = banks(llr, gather)
        print("frame at %d: LDPC ok %d/192, iterations %s" % (g, ok.sum(), np.bincount(its)))
        recs = records(words)
        for b in range(4):
            hdr = recs[b, :, :8]
            same = np.mean(np.all(hdr == hdr[0], 1))
            print("  bank %d ok %d/48 header %s  identical-in-24 %.2f" % (b, ok[b].sum(), hdr[0].tobytes().hex(), same))
