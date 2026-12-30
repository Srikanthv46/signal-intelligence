"""Walksnail Avatar goggle / VRX uplink: matched search for its fixed preamble (bench 2026-12-22).

The uplink (goggles -> air unit) sends 0.95 ms CP-OFDM bursts every 7.163 ms: 433 BPSK subcarriers of 10.94 kHz
(4.74 MHz), 802.16e-like numerology. Every burst starts with the same 308.6 us (3 symbol lengths) in both bench
captures (normalised correlation 0.98 across two sessions): the protocol's preamble. The blind CP scan finds the
bursts only above ~4 dB in-band SNR; correlating with the known preamble finds them below the noise floor.

Search (the common engine, preamble.py), per 9 MHz band slice (~11.2 MS/s, every 4 MHz across 5.1-6.0 GHz inside
the capture):
  1. delay-multiply P[n] = y[n] y*[n+D] (D = 64): the carrier offset becomes a constant phase, so one correlation
     with the template's own product covers every offset; robust z-score (median / MAD);
  2. candidates: the score folded over the 7.163 ms frame (the preamble repeats every frame) and the raw score;
  3. coherent check over every carrier (FFT of the template-matched product, then +-1 kHz):
     |ncc| sqrt(L) >= Z_COH (|ncc| sqrt(L) of noise is Rayleigh, E = 1; noise max over 9,589 checks: 5.2);
  4. purity: the preamble must explain >= half the above-noise power of its band (a chance match inside a strong
     signal does not);
  5. the other frames of the link, coherent at the found carrier (+- 40 us, +- 1 kHz), >= Z_TRACK.
Speed: the slice rate is the fast FFT length nearest 11.2 MS/s for the block, and the template is resampled to it
(band-limited, exact); tracking correlates by FFT. Every threshold is set against noise-only and real captures
(test_walksnail.py); AWGN sweep of the bench capture: all 5 bursts from +20 dB down to -8 dB in-band SNR (8/8
seeds, any carrier offset in the slice), most at -10 dB, none falsely.
"""
from __future__ import annotations

from . import preamble as PR
from .walksnail_tpl import IQ_INT8_B64, LENGTH, RATE

BAND = (5.100e9, 6.000e9)       # Walksnail Avatar 5.8 GHz band (+ margin); the uplink rides with the video link
FRAME_S = 7.163e-3              # burst period (bench: 7163.0 us in both captures)
BURST_S = 947.6e-6              # burst length: preamble + 7 symbols (bench)
BW_HZ = 433 * 10937.5           # 433 subcarriers
TU_S, CP_S = 1 / 10937.5, 1 / 10937.5 / 8
D = 64                          # delay of the delay-multiply (samples): best of 16 / 64 / 576 on the sweep
SLICE_HALF, SLICE_STEP, SLICE_EDGE = 4.5e6, 4.0e6, 2.4e6
MIN_FS = 10e6                   # the 4.74 MHz burst and its slice need a capture this wide
Z_COH = 8.0                     # coherent check of a candidate (noise max over 9,589 checks: 5.2)

SPEC = PR.Spec(name="walksnail uplink", b64=IQ_INT8_B64, length=LENGTH, rate=RATE, bands=(BAND,), frame_s=FRAME_S,
               burst_s=BURST_S, bw_hz=BW_HZ, d=D, slice_rate=RATE, slice_half=SLICE_HALF, slice_step=SLICE_STEP,
               slice_edge=SLICE_EDGE, min_fs=MIN_FS, n_fold=8, z_fold=3.5, n_raw=4, z_raw=6.0, z_coh=Z_COH,
               z_track=6.0, purity_gate=2.0, purity_min=0.5)
TPL = PR.template(SPEC)


def search(slicer, fs, fc, n, noise, log=None):
    """Walksnail uplink links in a block of n samples (preamble.search with SPEC). slicer(f_off, half_bw, rate) ->
    (y, ofs) (detector._slice32 on the block FFT); noise: the capture's noise floor, power per sample over fs.
    Returns [dict(center_off, ofs, bursts=[(t_s, z)], snr_db, z)], strongest first."""
    return PR.search(SPEC, slicer, fs, fc, n, noise, log=log)


def frame_period(times):
    """Burst period (s) from >= 2 burst starts on the frame lattice, or None."""
    return PR.frame_period(SPEC, times)
