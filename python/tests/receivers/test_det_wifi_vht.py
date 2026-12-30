#!/usr/bin/env python3
"""
test_det_wifi_vht.py -- 802.11ac (VHT) 20 MHz single-stream LDPC payloads (payload.decode_vht_payload).

Bench-verified on a real capture first (CageDroneRF Holy Stone HS720E, 5240 MHz, 2026-12-20: 160/160 LDPC
codewords, 19/19 MPDUs FCS-valid at MCS 0-2, bench/cdrf/vht/). Here the reference transmitter
(ofdm_tx.vht_ppdu) checks the conventions that differ from HT:

  1. Every single-stream MCS 0-7: VHT-SIG-A read (MCS, LDPC, LDPC extra symbol), A-MPDU byte-exact.
  2. The four VHT-only conventions each matter: VHT-SIG-B offset, pilot polarity p_{n+4}, LDPC tone
     mapper, N_pld from the symbol count. Undoing any one of them loses every codeword.
  3. What is declined, with a reason: 2+ streams, BCC (not yet seen on a real capture), 256-QAM, 40 MHz+.
  4. The OFDM plugin decodes it end to end and reports codewords, subframes and MAC headers.
"""
from __future__ import annotations

import numpy as np

from spectrum_intel.receivers.wifi import dsss_tx as D
from spectrum_intel.receivers.wifi import ldpc as LD
from spectrum_intel.receivers.wifi import ofdm_rx as W
from spectrum_intel.receivers.wifi import ofdm_tx as TX
from spectrum_intel.receivers.wifi import payload as P

FS, FC = 20e6, 5240e6
CHAN = dict(name="5g48", ch=48, freq_hz=FC, offset_hz=0.0, usable_half_hz=10e6, partial=False)
PARTS = [D.data_frame(n_payload=300, seq=40 + i) for i in range(3)]


def _vht(samples, snr_db=30, seed=0):
    n = int(len(samples) * 1.6) + 8000
    x = TX.scene([dict(samples=samples, f_hz=FC, t_s=1000 / FS, snr_db=snr_db)], n, FS, FC, seed=seed)
    v = [p for p in W.WifiDetector(FS, FC, channels=[CHAN]).run(x) if p.fmt == "VHT"]
    assert len(v) == 1, f"expected one VHT PPDU, got {len(v)}"
    return v[0]


def _decode(p):
    rx, e = p.extra["_rx"], p.extra
    return P.decode_vht_payload(rx[0], p.mcs, p.lsig_length, bool(e["short_gi"]), e["sgi_disambiguation"],
                                e["ldpc_extra"], chan_offset_hz=rx[1], usable_half_hz=rx[2])


def test_every_single_stream_mcs():
    for mcs in range(8):
        p = _vht(TX.vht_ppdu(TX.ampdu(PARTS), mcs=mcs))
        e = p.extra
        assert p.mcs == mcs and e["nsts_su"] == 1 and e["ldpc"] == 1 and e["group_id"] == 63, mcs
        r = _decode(p)
        assert r["n_codewords_ok"] == r["n_codewords"], mcs
        assert [bytes.fromhex(s["mpdu_hex"]) for s in r["subframes"] if s["fcs_ok"]] == PARTS, mcs
        assert r["service_ok"]


def test_ldpc_extra_symbol_is_read_from_sig_a():
    seen = set()
    for n in range(40, 400, 7):                       # some A-MPDU sizes need the extra LDPC symbol
        sym_init = int(np.ceil((8 * (n + 4) + 16) / 26))
        P_ = LD.params(0, 52, (1, 2), 1, npld=sym_init * 26)
        seen.add(P_["nsym"] > sym_init)
        if P_["nsym"] > sym_init:
            p = _vht(TX.vht_ppdu(TX.ampdu([D.data_frame(n_payload=n - 30, seq=1)]), mcs=0))
            assert p.extra["ldpc_extra"] == 1
            assert _decode(p)["n_fcs_ok"] == 1
            break
    assert True in seen


def test_each_vht_convention_is_needed():
    p = _vht(TX.vht_ppdu(TX.ampdu(PARTS), mcs=1))
    rx = p.extra["_rx"]
    tones, pil = P.VHT_LDPC_TONES.copy(), P.ht_pilots
    try:
        P.VHT_LDPC_TONES = np.arange(52)              # no tone mapper (HT order)
        assert _decode(p)["n_codewords_ok"] == 0
    finally:
        P.VHT_LDPC_TONES = tones
    try:
        P.ht_pilots = lambda n, nsts, z=3: pil(n, nsts, 3)      # HT pilot polarity p_{n+3}
        assert _decode(p)["n_fcs_ok"] == 0
    finally:
        P.ht_pilots = pil
    # HT-style length (no N_pld from the symbol count) and no VHT-SIG-B offset
    psdu = (P.vht_nsym(p.lsig_length) * 52 - 16) // 8
    r = P.decode_ht_payload(rx[0], 1, psdu, aggregation=True, chan_offset_hz=rx[1], usable_half_hz=rx[2], ldpc=1)
    assert r["n_fcs_ok"] == 0


def test_declined_with_a_reason():
    assert P.vht_decodable(20, 2, 1, 4) == (False, "2 spatial streams (needs as many antennas)")
    assert not P.vht_decodable(20, 1, 0, 2)[0] and "BCC" in P.vht_decodable(20, 1, 0, 2)[1]
    assert not P.vht_decodable(20, 1, 1, 8)[0]
    assert not P.vht_decodable(80, 1, 1, 2)[0]
    assert not P.vht_decodable(40, 1, 1, 2, fs=61.44e6)[0]
    assert P.vht_decodable(20, 1, 1, 7) == (True, "")


def test_plugin_reports_the_payload():
    from spectrum_intel.receivers.wifi.plugin_ofdm import _records

    class Cap:
        fs, fc = FS, FC
    n = 60000
    x = TX.scene([dict(samples=TX.vht_ppdu(TX.ampdu(PARTS), mcs=2), f_hz=FC, t_s=1000 / FS, snr_db=30)], n, FS, FC)
    recs = [r for r in _records(W.WifiDetector(FS, FC, channels=[CHAN]).run(x), Cap) if r["fmt"] == "VHT"]
    assert len(recs) == 1
    r = recs[0]
    assert r["fcs_ok"] and r["n_fcs_ok"] == 3 and r["coding"] == "LDPC" and "payload_note" not in r
    assert r["ldpc_codewords_ok"].split("/")[0] == r["ldpc_codewords_ok"].split("/")[1]
    assert len(r["macs"]) == 3


if __name__ == "__main__":
    for snr in (4, 6, 8, 10, 12):
        ok = 0
        for s in range(5):
            try:
                ok += _decode(_vht(TX.vht_ppdu(TX.ampdu(PARTS), mcs=2), snr_db=snr, seed=s))["n_fcs_ok"]
            except AssertionError:
                pass                                  # not detected at this SNR
        print(f"MCS 2, {snr} dB: {ok}/15 MPDUs")
