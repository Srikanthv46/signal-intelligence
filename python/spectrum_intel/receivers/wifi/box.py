"""Box mode: the Wi-Fi receivers on one detection box instead of a whole block.

A box is the IQ of one detection, already mixed to baseband and band-limited by the caller (e.g. a detector
plus extractor: a time-frequency box cut from the wideband stream). It is short (tens of microseconds to a few
milliseconds) and carries no noise-only stretch, so the block front end (STFT energy detection, noise floor,
spectrogram band finding) has nothing to work with. What the receivers need is still there: the preamble of each
PPDU and the span the box covers.

The channels and clocks are the ones the block scan uses:
- standard 20 MHz channels: ofdm_rx.channel_plan, keeping the channels the box overlaps;
- 802.11 at another clock (5 / 10 MHz, vendor clocks): ofdm_scaled.scan_bands on the box's own span (its
  numerology measured from the box, then the time-scaled decode);
- 802.11b DSSS: dsss.scan, on the 2.4 GHz channels whose centre lies in the box (box_dsss_channels).

A box ends where the burst ends, but the receiver reads a fixed window past each preamble (L-SIG and the first
data symbols: 576 samples at 20 MSps); a short PPDU (an ACK is 28 us) leaves less than that. In a block the quiet
air after the PPDU fills the window; here PAD_S of zeros at both ends of the box stand in for it, and the packet
times are moved back to the box's own sample index.

    box_ofdm_channels(fc, fs, lo, hi)   -> standard channels for WifiDetector(channels=...)
    padded(x, fs)                       -> (box with PAD_S zeros at both ends, n_pad)
    box_ofdm(y, fs, fc, lo, hi, n_pad)  -> ([ofdm_rx.Packet], WifiDetector) on those channels, box time
    box_scaled(y, fs, fc, lo, hi, n_pad)-> [ofdm_scaled.Link], box time
    box_dsss_channels(lo, hi)           -> {channel: centre Hz}
"""
from __future__ import annotations

import numpy as np

from . import ofdm_rx as W
from . import ofdm_scaled as S

PAD_S = 40e-6                    # quiet air added at both ends of the box (>= the 576-sample window at 20 MSps)

MIN_STANDARD_SPAN_HZ = 12e6      # a box narrower than this cannot hold a 20 MHz channel's preamble
USABLE_MARGIN_HZ = 0.4e6         # ofdm_rx's guard inside usable_half_hz (see box_ofdm_channels)
MIN_OVERLAP = 0.5                # share of a channel's occupied band (16.6 MHz) the box must cover


def box_ofdm_channels(fc, fs, lo, hi):
    """Standard 20 MHz channels (ofdm_rx.channel_plan) that the box [lo, hi] covers."""
    if hi - lo < MIN_STANDARD_SPAN_HZ:
        return []
    out = []
    # the box's passband about fc: subcarriers outside it are erased (ofdm_rx keeps |f| <= usable_half - 0.4 MHz,
    # so usable_half = passband half-width + 0.4 MHz erases exactly what lies beyond the filter's cutoff)
    half = (hi - lo) / 2 + USABLE_MARGIN_HZ
    for c in W.channel_plan(fc, fs, fs):
        f = c["freq_hz"]
        ov = min(hi, f + 8.3e6) - max(lo, f - 8.3e6)
        if ov >= MIN_OVERLAP * 16.6e6:
            out.append(dict(c, usable_half_hz=min(c["usable_half_hz"], half), partial=True))
    return out


def padded(x, fs, pad_s=PAD_S):
    """The box with pad_s of zeros at both ends, and the number of samples added in front."""
    n = int(round(pad_s * fs))
    z = np.zeros(n, np.result_type(x, np.complex64))
    return np.concatenate([z, np.asarray(x), z]), n


def _unpad(p, n, n_box, fs):
    """A Packet found in the padded box -> sample index and times of the box itself."""
    p.start_sample = int(min(max(p.start_sample - n, 0), n_box))
    p.end_sample = int(min(max(p.end_sample - n, 0), n_box))
    p.start_us = round(p.start_sample / fs * 1e6, 3)
    p.end_us = round(p.start_us + p.duration_us, 3)
    return p


def box_offgrid_channels(y, fs, fc, lo, hi, n_pad, tried=()):
    """The block flow's off-grid search on a box: when the box's 3.2 us cyclic-prefix correlation stands out
    (ofdm_rx.OFFGRID_MIN_CORR, OFFGRID_RATIO x the reference lags, as ofdm_rx.offgrid_plan tests each slice), the
    blind 1 MHz centres (ofdm_rx.scan_plan) whose 20 MHz channel the box covers, less the channels already tried."""
    if hi - lo < MIN_STANDARD_SPAN_HZ:
        return []
    x = np.asarray(y[n_pad:len(y) - n_pad], np.complex128)
    L = int(round(3.2e-6 * fs))
    refs = [int(round(t * fs)) for t in W.OFFGRID_REF_LAGS_S]
    if len(x) <= max(L + 1, *refs) + 16:
        return []
    e = float(np.sum(np.abs(x) ** 2)) + 1e-30
    r = [abs(np.vdot(x[:-lag], x[lag:])) / e for lag in (L - 1, L, L + 1, *refs)]
    pk, ref = max(r[:3]), float(np.median(r[3:]))
    if not (pk >= W.OFFGRID_MIN_CORR and pk >= W.OFFGRID_RATIO * ref):
        return []
    half = (hi - lo) / 2 + USABLE_MARGIN_HZ
    out = []
    for c in W.scan_plan(fc, fs, fs):
        f = c["freq_hz"]
        if any(abs(f - t) < 0.5e6 for t in tried):
            continue
        if min(hi, f + 8.3e6) - max(lo, f - 8.3e6) >= MIN_OVERLAP * 16.6e6:
            out.append(dict(c, usable_half_hz=min(c["usable_half_hz"], half), partial=True))
    mid = (lo + hi) / 2
    return sorted(out, key=lambda c: abs(c["freq_hz"] - mid))          # nearest the box centre first


def box_ofdm(y, fs, fc, lo, hi, n_pad):
    """802.11 OFDM PPDUs in a padded box (y: the box with n_pad zeros at both ends), as the block scan finds them:
    the standard channels the box covers, then (nothing decoded there) the off-grid search. ([Packet] in box
    samples, detector) or ([], None) when no channel fits."""
    n_box = len(y) - 2 * n_pad
    ch = box_ofdm_channels(fc, fs, lo, hi)
    pk, det = [], None
    if ch:
        det = W.WifiDetector(fs, fc, channels=ch, gate_power=False)
        pk = det.run(y, valid_end=n_pad + n_box)
    if not pk:
        # nearest centre first, stop at the first that decodes: a PPDU decodes on the centres within the STF CFO
        # range of its own (+-625 kHz), and the block flow keeps one of them (ofdm_rx._merge_grid / _dedupe)
        for c in box_offgrid_channels(y, fs, fc, lo, hi, n_pad, [c["freq_hz"] for c in ch]):
            d2 = W.WifiDetector(fs, fc, channels=[c], gate_power=False)
            pk = d2.run(y, valid_end=n_pad + n_box)
            if det is not None:
                det.rejects += d2.rejects
            else:
                det = d2
            if pk:
                break
    return [_unpad(p, n_pad, n_box, fs) for p in pk], det


def box_scaled(y, fs, fc, lo, hi, n_pad):
    """802.11 links at a non-standard clock in a padded box: numerology of the box span, then the time-scaled
    decode; packets in box samples."""
    if fs < 4e6 or hi <= lo:
        return []
    n_box = len(y) - 2 * n_pad
    links = S.scan_bands(y, fs, fc, [S.box_band(len(y), fs, lo, hi)], gate_power=False, valid_end=n_pad + n_box,
                         half_hz=(hi - lo) / 2, box=True)
    for ln in links:
        ln.packets = [_unpad(p, n_pad, n_box, fs) for p in ln.packets]
    return links


def box_dsss_channels(lo, hi, table):
    """2.4 GHz DSSS channels (table: {channel: centre Hz}) whose centre lies in the box. (Only the channels near the
    box centre was tried, 2026-12-25: a 22 MHz box also holds real PPDUs 10 MHz off its centre; every channel stays.)"""
    return {c: f for c, f in table.items() if lo <= f <= hi}
