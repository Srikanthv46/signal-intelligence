"""Emitter association of blind CP-OFDM links and hops of any make (emitters/association.py: _cp_wrapped,
_share_nominals, the wrapped-oscillator cue, the hop lattice with symbol slips, drone-system linking).

Bench 2026-11-27 (LIVE_DJI_O4PLUS_MINI5PRO_5770MHz, LIVE_DJI_O4_MINI4PRO_2480MHz): the carrier of an unknown
system's burst is known only modulo its subcarrier spacing; one crystal gives the same residual against the x.5 MHz
raster on every burst and hop. Synthetic capture: 16 ms at 30.72 MSps around 5770 MHz, 15 kHz CP-OFDM (2048, CP
144). Radio A (offset +6600 Hz) sends a 9 MHz video link at 5762 MHz and 4.4 MHz uplink hops; radio B (-2000 Hz) is a
second controller hopping on the same channels on its own 5 ms clock. One of A's hops has a band fit 440 kHz off (it
rounds to the neighbouring raster point), and the energy edges are 10-40 us early or late."""
import numpy as np
import pytest

from spectrum_intel.core.emission import Emission
from spectrum_intel.receivers.emitters import association as A

FS, FC = 30.72e6, 5.770e9
N, CP = 2048, 144
SYM = N + CP
L = int(0.016 * FS)
CFO_A, CFO_B = 6600.0, -2000.0
VIDEO_OFF, VIDEO_SC, VIDEO_SYMS = -8.0e6, 600, 40
HOP_SC, HOP_SYMS = 293, 11
# (start s, channel offset Hz, radio, band-centre fit error Hz, energy-edge error s)
HOPS = [(3.05e-3, 3.5e6, "A", 0.0, -20e-6), (8.05e-3, 8.0e6, "A", 0.0, 10e-6), (13.05e-3, 8.0e6, "A", 440e3, -35e-6),
        (1.20e-3, 3.5e6, "B", 0.0, 5e-6), (6.20e-3, 12.5e6, "B", 0.0, -15e-6), (11.20e-3, 8.0e6, "B", 0.0, 25e-6)]
VIDEO_T0 = [0.0, 5.0e-3, 10.0e-3]
HOP_FEATS = dict(tu_us=66.6667, cp_us=4.6875, symbol_us=71.3542, scs_khz=15.0, hop_period_ms=5.0, hop_bw_mhz=4.4)
LINK_FEATS = dict(tu_us=66.6667, cp_us=4.6875, symbol_us=71.3542, scs_khz=15.0)


def _ofdm(rng, nsym, nsc):
    k = np.r_[1:nsc // 2 + 1, N - (nsc - nsc // 2):N]
    out = []
    for _ in range(nsym):
        S = np.zeros(N, complex)
        S[k] = (rng.choice([-1, 1], k.size) + 1j * rng.choice([-1, 1], k.size)) / np.sqrt(2)
        s = np.fft.ifft(S) * np.sqrt(N * N / nsc)
        out.append(np.r_[s[-CP:], s])
    return np.concatenate(out)


def _synth(seed=3):
    rng = np.random.default_rng(seed)
    n = np.arange(L)
    x = (rng.standard_normal(L) + 1j * rng.standard_normal(L)) * 0.05
    for t in VIDEO_T0:
        b = _ofdm(rng, VIDEO_SYMS, VIDEO_SC)
        a = int(round(t * FS))
        x[a:a + len(b)] += b * np.exp(2j * np.pi * (VIDEO_OFF + CFO_A) * n[a:a + len(b)] / FS)
    for t, f, r, _, _ in HOPS:
        b = 0.3 * _ofdm(rng, HOP_SYMS, HOP_SC)
        a = int(round(t * FS))
        x[a:a + len(b)] += b * np.exp(2j * np.pi * (f + (CFO_A if r == "A" else CFO_B)) * n[a:a + len(b)] / FS)
    return x.astype(np.complex64)


def _emissions():
    em = []
    for t in VIDEO_T0:
        c = (FC + VIDEO_OFF) / 1e6
        em.append(Emission("digital_vtx", "ofdm_link_15kHz", t * 1e6, (t + VIDEO_SYMS * SYM / FS) * 1e6,
                           c - 4.5, c + 4.5, c, 15.0, 0.6, features=dict(LINK_FEATS)))
    for t, f, r, ferr, terr in HOPS:
        c = (FC + f + ferr) / 1e6
        em.append(Emission("digital_vtx", "ofdm_hop_15kHz", (t + terr) * 1e6, (t + HOP_SYMS * SYM / FS) * 1e6,
                           c - 2.2, c + 2.2, c, 10.0, 0.6, features=dict(HOP_FEATS, radio=r)))
    return em


@pytest.fixture(scope="module")
def measured():
    em = _emissions()
    A.measure_fingerprints(_synth(), FS, FC, em, notch_hz=[(1e9, 1.0)])
    return em


def _wrapdiff(a, b, w=15000.0):
    return (a - b + w / 2) % w - w / 2


def test_wrapped_offset_and_cp_grid_start(measured):
    for e in measured:
        f = e.features
        truth = CFO_B if f.get("radio") == "B" else CFO_A
        assert abs(_wrapdiff(f["cfo_wrapped_hz"], truth)) < 150, (e.label, e.start_us, f["cfo_wrapped_hz"])
        assert f["timing_source"] == "cp_grid"
    for (t, _, _, _, _), e in zip(HOPS, [e for e in measured if "hop" in e.label]):
        assert abs(e.features["t_start_us"] - t * 1e6) < 1.0          # first symbol on the CP grid, not the edge


def test_misfit_band_shares_the_channel_nominal(measured):
    hop = [e for e in measured if "hop" in e.label][2]                 # band fit 440 kHz high: 5778.44 MHz
    assert round(hop.center_mhz * 2) / 2 == 5778.5
    assert hop.features["raster_nominal_hz"] == 5778.0e6               # taken from the same-channel hop


def test_two_controllers_separate_and_link_to_their_drone(measured):
    ems = A.associate(measured, FC)
    hops = [m for m in ems if m.label == "ofdm_hop_15kHz"]
    vids = [m for m in ems if m.label == "ofdm_link_15kHz"]
    assert len(vids) == 1 and len(hops) == 2
    radio = {m.emitter_id: {measured[i].features["radio"] for i in m.members} for m in hops}
    assert sorted(map(sorted, radio.values())) == [["A"], ["B"]]
    a = next(m for m in hops if radio[m.emitter_id] == {"A"})
    b = next(m for m in hops if radio[m.emitter_id] == {"B"})
    assert len(a.members) == 3 and len(b.members) == 3
    assert abs(_wrapdiff(a.fingerprint["cfo_wrapped_hz"], CFO_A)) < 150
    assert abs(_wrapdiff(b.fingerprint["cfo_wrapped_hz"], CFO_B)) < 150
    # the video links to controller A only (B's offset is 6.4 kHz away), with the chance probability stated
    assert [lk["other"] for lk in vids[0].linked] == [a.emitter_id]
    assert vids[0].linked[0]["p_chance"] <= A.LINK_P_CHANCE_MAX
    assert not any(lk["other"] == vids[0].emitter_id for lk in b.linked)
    sep = next(s for s in a.separation if s["other"] == b.emitter_id)
    assert sep["verdict"] == "DIFFERENT radio"


def test_wrapped_cue_edges():
    def em(r, nom, t=0.0, sig=100.0):
        return Emission("digital_vtx", "ofdm_hop_15kHz", t, t + 800, nom / 1e6 - 2.2, nom / 1e6 + 2.2, nom / 1e6, 10.0,
                        0.6, features=dict(HOP_FEATS, cfo_wrapped_hz=r, cfo_wrapped_sigma_hz=sig, cfo_wrap_hz=15000.0,
                                           raster_nominal_hz=nom, raster_step_hz=0.5e6, t_start_us=t, t_sigma_us=0.5))
    m = A._model(em(0, 5.77e9))
    assert m is A.DIGITAL_HOP or m["lattices"] == [(5000.0, (0.0,), 1.0)]
    # across the +-7.5 kHz wrap: +7400 and -7450 Hz are 150 Hz apart
    assert A._cue_oscillator(em(7400, 5.77e9), em(-7450, 5.77e9), m)["llr"] > 1.5
    assert A._cue_oscillator(em(7400, 5.77e9), em(0, 5.77e9), m)["llr"] < -1.5
    # a raster slip (step mod SCS = 5 kHz) between two channels is an outlier, not a veto
    llr = A._cue_oscillator(em(1400, 5.7925e9), em(6400, 5.793e9), m)["llr"]
    assert -2.0 < llr < 1.0
    # too imprecise to say anything modulo 15 kHz
    assert A._cue_oscillator(em(0, 5.77e9, sig=4000), em(0, 5.77e9), m) is None
