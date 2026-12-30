"""Bench prototype: 20 MHz single-stream VHT (802.11ac) payload, LDPC or BCC, through the HT decoder.

VHT 20 MHz 1-SS differs from HT 20 MHz 1-SS only in (802.11-2020 Clause 21):
  * preamble: L-STF L-LTF L-SIG | VHT-SIG-A (2) | VHT-STF | VHT-LTF (1 for N_STS 1) | VHT-SIG-B | data,
    so data starts one symbol later than HT with one HT-LTF  -> pass n_ltf=2 to the HT decoder;
  * pilot polarity: data symbol n uses p_{n+4} (VHT-SIG-B took p_3), HT uses p_{n+3};
  * length: no length in SIG-A; N_SYM comes from L-SIG (+ short-GI disambiguation), and the LDPC
    parameters from N_pld = N_SYM_init * N_DBPS (not from the PSDU byte count);
  * LDPC tone mapping (21.3.10.9.2, all VHT LDPC; HT has none): coded point k goes on data subcarrier
    t(k) = D_TM * (k mod (N_SD / D_TM)) + floor(k * D_TM / N_SD), D_TM = 4 and N_SD = 52 at 20 MHz;
  * SERVICE bits 8..15 carry the CRC-8 of VHT-SIG-B (HT: zero); always an A-MPDU.
Usage: vht_bench.py <sigmf-meta>  -> per VHT PPDU: MPDUs with FCS.
"""
import sys
import numpy as np
from spectrum_intel.io import sigmf
from spectrum_intel.receivers.wifi import ofdm_rx as W, payload as WP, ldpc as LD

_ht_pilots, _params, _sc = WP.ht_pilots, LD.params, W.HT_DATA_SC.copy()


def vht_nsym(lsig_length, short_gi, disamb, n_ltf=1):
    t = (lsig_length + 3) // 3 * 4 - 12 - 4 * n_ltf - 4          # us after SIG-A 8, VHT-STF 4, VHT-LTFs, SIG-B 4
    return t // 4 if not short_gi else int(t / 3.6) - disamb


def decode_vht(rx, mcs, lsig_length, short_gi, ldpc_extra, disamb, chan_offset_hz=0.0, usable_half_hz=1e12):
    nbpsc, (p, q) = WP.HT_MCS[mcs]
    ncbps = 52 * nbpsc
    ndbps = ncbps * p // q
    nsym = vht_nsym(lsig_length, short_gi, disamb)
    nsym_init = nsym - ldpc_extra
    psdu = (nsym_init * ndbps - 16) // 8

    def params(length_bytes, ncbps_, rate, m_stbc=1):
        P = _params(0, ncbps_, rate, m_stbc)             # shape only; recomputed below from N_pld
        npld, navbits = nsym_init * ndbps, nsym_init * ncbps_
        R = p / q
        if navbits <= 648:
            ncw, L = 1, (1296 if navbits >= npld + 912 * (1 - R) else 648)
        elif navbits <= 1296:
            ncw, L = 1, (1944 if navbits >= npld + 1464 * (1 - R) else 1296)
        elif navbits <= 1944:
            ncw, L = 1, 1944
        elif navbits <= 2592:
            ncw, L = 2, (1944 if navbits >= npld + 2916 * (1 - R) else 1296)
        else:
            ncw, L = int(np.ceil(npld / (1944 * R))), 1944
        K = L * p // q
        nshrt = max(0, ncw * K - npld)
        npunc = max(0, ncw * L - navbits - nshrt)
        if ((npunc > 0.1 * ncw * L * (1 - R) and nshrt < 1.2 * npunc * R / (1 - R))
                or npunc > 0.3 * ncw * L * (1 - R)):
            navbits += ncbps_
            npunc = max(0, ncw * L - navbits - nshrt)
        nrep = max(0, int(round(navbits - ncw * L * (1 - R) - npld)))
        P.update(npld=npld, navbits=navbits, nsym=navbits // ncbps_, ncw=ncw, L=L, K=K, nshrt=nshrt,
                 npunc=npunc, nrep=nrep)
        return P

    WP.ht_pilots = lambda n, nsts: WP.HT_PILOT_PSI[nsts][:, (n + np.arange(4)) % 4] * W.PILOT_POL[(n + 4) % 127]
    WP.HT_MAX_LENGTH = 16384                             # a 5.5 ms VHT PPDU at MCS 2 is ~12 kB
    LD.params = params
    k = np.arange(52)
    W.HT_DATA_SC = _sc[4 * (k % 13) + k // 13]            # LDPC tone mapper, 20 MHz
    try:
        return WP.decode_ht_payload(rx, mcs, psdu, short_gi=bool(short_gi), aggregation=True, n_ltf=2,
                                    chan_offset_hz=chan_offset_hz, usable_half_hz=usable_half_hz, ldpc=1)
    finally:
        WP.ht_pilots, LD.params, W.HT_DATA_SC = _ht_pilots, _params, _sc


if __name__ == "__main__":
    c = sigmf.load(sys.argv[1])
    for pk in W.WifiDetector(c.fs, c.fc).run(c.iq):
        e = pk.extra
        if pk.fmt != "VHT" or e.get("nsts_su") != 1 or not e.get("ldpc"):
            continue
        rx = e["_rx"]
        best = None
        for extra in (0, 1):
            for dis in ((0, 1) if e.get("short_gi") else (0,)):
                try:
                    r = decode_vht(rx[0], pk.mcs, pk.lsig_length, e.get("short_gi"), extra, dis, rx[1], rx[2])
                except Exception as ex:
                    print("  err", extra, dis, ex); continue
                key = (r.get("n_codewords_ok", 0), r["n_fcs_ok"])
                if best is None or key > best[0]:
                    best = (key, extra, dis, r)
        if best is None:
            continue
        (cw, nf), extra, dis, r = best
        print(f"{pk.start_us:9.0f} us MCS{pk.mcs} L={pk.lsig_length} snr {pk.snr_db}  ldpc_extra={extra} "
              f"cw {r.get('n_codewords_ok')}/{r.get('n_codewords')}  subframes {r['n_subframes']} fcs_ok {nf}")
        for s in r["subframes"][:3]:
            print("     ", s["fcs_ok"], s["length_bytes"], s["mpdu_hex"][:96])
