"""Pipeline plugin: single-carrier PSK / DSSS data links on unexplained energy boxes (wraps .detector; research,
PLAN I1, research/drone_transmitters/22_india_defence_drones.md)."""
from __future__ import annotations

import re

from spectrum_intel.core.bands_india import band_keys, uav_link_band
from spectrum_intel.decode.base import Decoder, result
from spectrum_intel.decode.emission_adapter import _clean

CELLULAR = re.compile(r"^[bn]\d")          # LTE / NR band keys: WCDMA / CDMA are the operators'
PULSED = {"arns_l", "rnss_l5", "radalt"}    # DME / SSR / ADS-B pulses, FMCW altimeters
MIN_BW, MAX_BW = 0.8e6, 40e6
MIN_SNR_DB = 6.0
MIN_ON_S = 1e-3
WIFI_B_MCPS = 11.0                          # 802.11b / g DSSS chips in the 2.4 GHz band: the Wi-Fi receiver's
CONFIDENCE = 0.55
LABEL = "Single-carrier PSK / DSSS data link"


class DsssLinkDecoder(Decoder):
    name = "dsss_link"
    protocol = "single-carrier PSK / DSSS data link"
    method = "receivers.dsss_link: envelope, delay-product chip-rate line, width / rate, x^2 / x^4 carrier line (research)"
    steps = ["gate: an unexplained energy box 0.8-40 MHz wide, >= 6 dB, >= 1 ms of bursts, outside cellular and "
             "pulsed aeronautical bands",
             "slice at 3 x its width (capture FFT), its bursts only (<= 2^16 samples); envelope k = E|x|^4 / E^2|x|^2 "
             "<= 1.9 (PSK + noise; pulses / OFDM / noise ~2 or more)",
             "chip rate: symmetric lines (>= 12 dB, +-f within 6 dB) in the spectrum of x(t) x*(t - ~Tc/2) over 0.3-1.3 "
             "x the width; the lowest within 6 dB of the strongest, parabolic refinement",
             "width / chip rate 0.7-2.4 (rectangular chips ~2, RRC 1 + alpha)",
             "modulation: one dominant line in x^2 (BPSK) or x^4 (QPSK / QAM), chip-rate sidelines allowed; a two-tone "
             "x^2 spectrum is GFSK / MSK: refused; the line / n gives the carrier"]

    def can_decode(self, sig, ctx):
        if not (MIN_BW <= sig.bw <= MAX_BW) or sig.snr_db is None or sig.snr_db < MIN_SNR_DB:
            return False
        if sum(b.t1 - b.t0 for b in sig.bursts) < MIN_ON_S:
            return False
        keys = band_keys(sig.f0, sig.f1)
        return not any(CELLULAR.match(k) for k in keys) and not PULSED & set(keys)

    def decode(self, sig, ctx):
        from .detector import analyse
        r = analyse(ctx.ch, sig.f0, sig.f1, [(b.t0, b.t1) for b in sig.bursts])
        if r["class"] is None:
            return result("not_possible", self.method, self.steps, reason=f"not a PSK / DSSS link: {r['why']}")
        rc = r["chip_rate_mcps"]
        if "ism_24" in band_keys(sig.f0, sig.f1) and abs(rc - WIFI_B_MCPS) < 0.2:
            return result("not_possible", self.method, self.steps,
                          reason="11 Mchip/s DSSS in the 2.4 GHz band: 802.11b / g, left to the Wi-Fi receiver")
        bc = uav_link_band(r["carrier_mhz"] * 1e6)
        mod = r["modulation"]
        label = f"{LABEL} ({rc:.3g} Mchip/s, {mod}-like)" + (" in the " + bc.split(" (")[0] if bc else "")
        fields = _clean({k: v for k, v in r.items() if k not in ("class", "why")})
        if bc:
            fields["band_context"] = bc
        ev = (f"chip / symbol-rate line at {rc} Mchip/s in the delay product ({r['rate_line_db']} / "
              f"{r['rate_line_neg_db']} dB at +- the rate), width {r['bw_mhz']} MHz = {r['bw_over_rate']} x the rate, "
              f"envelope k {r['envelope_k']}, one carrier line in x^{2 if mod == 'BPSK' else 4} "
              f"({r['x2_line_db'] if mod == 'BPSK' else r['x4_line_db']} dB, "
              f"{r['x2_dominance_db'] if mod == 'BPSK' else r['x4_dominance_db']} dB over the next) -> carrier "
              f"{r['carrier_mhz']} MHz; {r['duration_ms']} ms analysed")
        if bc:
            ev += f"; band: {bc}"
        return result("partial", self.method, self.steps, fields,
                      "chip rate and modulation measured; single-carrier PSK and DSSS are not separable without the "
                      "spreading code, and the payload is unknown (military links are encrypted)",
                      label=label, confidence=CONFIDENCE, modulation=f"{mod}-like single carrier, {rc} Mchip/s",
                      evidence=ev, span=(sig.f0, sig.f1))


PLUGINS = [DsssLinkDecoder()]
