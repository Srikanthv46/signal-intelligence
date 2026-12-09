"""Pipeline plugin: microwave ovens (wraps .detector)."""
from __future__ import annotations

from spectrum_intel.decode.base import result
from spectrum_intel.decode.emission_adapter import EmissionReceiver, _clean

from .detector import BAND_HZ


class MicrowaveOvenDecoder(EmissionReceiver):
    name = "microwave_oven"
    protocol = "microwave oven"
    key = "microwave_oven"
    method = "receivers.microwave_oven (mains-gated magnetron ridge)"
    steps = ["ridge: the energy detector's coarse STFT (1024-pt Hann) in 2400-2500 MHz, log power over each bin's "
             "median, smoothed 4 frames x 3 bins; per frame the peak bin and its excess",
             "bursts: ridge runs >= 12 dB moving < 1 MHz per frame for 2.5-12 ms whose median-filtered track spans "
             "1-15 MHz (an arch: it rises and falls), extended over the noisy start / end of the half-cycle; "
             "on-time 3.5-11 ms",
             "mains gating: bursts spaced one mains period apart (20 ms at 50 Hz, 16.7 ms at 60 Hz, +-3 ms)"]

    MIN_RATE_HZ = 20e6               # schema/requirements.json microwave_oven.min_sample_rate_hz

    def run_detector(self, ctx):
        from .detector import detect
        rate = min(ctx.cap.fs, ctx.cap.bandwidth_hz or ctx.cap.fs)
        if rate < self.MIN_RATE_HZ:
            return []
        C = ctx.det.coarse
        return detect(fs=ctx.cap.fs, fc=ctx.cap.fc, spec=(C.P, C.f, C.dt))

    def in_range(self, lo, hi):
        return lo < BAND_HZ[1] and hi > BAND_HZ[0]

    def group_key(self, e):
        return "oven"

    def finish(self, sig, em, ctx):
        sig.detection["description"] = (
            f"defined by the microwave_oven receiver: {len(em)} burst(s) of one strong carrier whose frequency "
            f"rises and falls a few MHz during each mains half-cycle (a magnetron), not by energy alone")

    def summarise(self, em, sig):
        F = em[0].features
        mains, gated = F["mains_hz"], F["mains_gated"]
        fields = _clean({
            "n_bursts": len(em), "mains_gated": gated, "mains_hz": mains,
            "mains_hz_candidates": F["mains_hz_candidates"], "spacings_ms": F["spacings_ms"],
            "bursts": [{"t_start_s": round(e.start_us * 1e-6, 5), "t_end_s": round(e.end_us * 1e-6, 5),
                        **{k: e.features[k] for k in ("on_ms", "cut_by_block_edge", "track_low_mhz",
                                                      "track_high_mhz", "track_span_mhz", "shape",
                                                      "peak_position", "ridge_db", "track_mhz")}} for e in em]})
        on = [e.features["on_ms"] for e in em if not e.features["cut_by_block_edge"]]
        shapes = sorted({e.features["shape"] for e in em})
        ev = (f"{len(em)} burst(s) of one carrier moving {min(e.features['track_span_mhz'] for e in em):.1f}-"
              f"{max(e.features['track_span_mhz'] for e in em):.1f} MHz ({', '.join(shapes)})"
              + (f", on {min(on):.1f}-{max(on):.1f} ms" if on else "")
              + (f", spaced {', '.join(f'{s:.1f}' for s in F['spacings_ms'])} ms = one mains period ("
                 + (f"{mains:.0f} Hz" if mains else " or ".join(f"{h:.0f}" for h in F["mains_hz_candidates"]) + " Hz")
                 + ")" if gated else ", mains period not confirmed (one burst, or spacing off the mains period)")
              + "; no modulation")
        return result("partial", self.method, self.steps, fields,
                      "a microwave oven carries no data: the mains-gated arch is the evidence",
                      label="Microwave oven-like", confidence=em[0].confidence,
                      modulation="unmodulated (magnetron)", evidence=ev,
                      span=(min(e.f_lo_mhz for e in em) * 1e6, max(e.f_hi_mhz for e in em) * 1e6))


PLUGINS = [MicrowaveOvenDecoder()]
