"""Bluetooth LE connection packets on the data channels (LE 1M PHY), checked without the connection's parameters.

A connection packet is preamble (8 alternating bits) + access address (32 bits, random per connection) + PDU
(16-bit header + payload, whitened with the data channel index) + CRC-24 (poly 0x00065B) whose init (CRCInit) is
random per connection too (Core Spec Vol 6 Part B 2.1, 3.1.1, 3.2). One packet alone cannot be checked: any 24 bits
are the CRC of some init. The CRC is affine in its init, so the init is recovered from each packet by running the
CRC register backwards from the transmitted CRC over the PDU (the method of Ryan, "Bluetooth: With Low Energy
Comes Low Security", WOOT 2013). Packets of one connection share the access address and the init: two packets of
distinct content giving the same (access address, init) are a connection with chance ~2^-23 for wrong bits
(verify_links; each packet also offers the init with its last CRC bit flipped, which the transmitter's ramp-down
can flip: synthetic packets at 20 dB lose it).

A single packet is kept as a candidate only when its header length field matches the burst length (the burst is cut
-10 / +6 us around the measured edges) and its LLID is valid (an empty PDU has LLID 1).

Bench 2026-12-17 (OLEE2 2440 MHz captures): a central / peripheral exchange on data channel 9 (2422 MHz), access
address 0x50654AAD, two empty PDUs 134 us apart (T_IFS 150 us), NESN 0 -> 1, the same CRCInit 0x0000B1.
Depends on numpy only.

    try_decode(y, ofs, ch) -> dict | None
    crc_init(pdu_bits, crc_bits) -> int
    verify_links(decs) -> list[dict | None]
"""
from __future__ import annotations

import numpy as np

RATE = 1e6                     # LE 1M PHY
FILTER_HZ = 0.6e6
ADV_AA = 0x8E89BED6
PRE_BITS = 7                   # alternating bits before the access address (8 sent; the first can fall in the ramp-up)
MAX_LEAD_BITS = 40             # the preamble starts within the first bits of the cut burst (cut -10 us)
TAIL_BITS = (0, 24)            # bits after the CRC: the +6 us cut, the ramp-down and the edge measurement (up to ~10 us late)
MIN_VERIFIED = 2               # distinct packets sharing (access address, CRCInit)
LLID_NAME = {1: "LL data continuation / empty", 2: "LL data start / complete", 3: "LL control"}
POLY_TAPS = (1, 3, 4, 6, 9, 10)


def dewhiten(bits, ch: int) -> np.ndarray:
    """Data whitening x^7 + x^4 + 1, register = 1 followed by the 6-bit channel index (MSB first)."""
    reg = [1] + [(ch >> (5 - i)) & 1 for i in range(6)]
    out = np.empty(len(bits), np.uint8)
    for i, b in enumerate(bits):
        o = reg[6]
        out[i] = int(b) ^ o
        reg = [o] + reg[:6]
        reg[4] ^= o
    return out


def crc_init(pdu, crc) -> int:
    """CRCInit that makes the transmitted 24 CRC bits the CRC-24 of the PDU bits (both in air order): the LFSR of the
    spec (register position 0 = LSB of the init, position 23 sent first) stepped backwards."""
    reg = [int(v) for v in crc[::-1]]
    for b in pdu[::-1]:
        fb = reg[0]
        old = [0] * 24
        for p in range(1, 24):
            old[p - 1] = reg[p] ^ (fb if p in POLY_TAPS else 0)
        old[23] = fb ^ int(b)
        reg = old
    return sum(r << i for i, r in enumerate(reg))


def _aa_ok(aa: int) -> bool:
    """Access address rules a link layer follows (Vol 6 Part B 2.1.2): not the advertising one, no more than six
    equal bits in a row, not all-alternating."""
    if aa == ADV_AA or aa in (0x55555555, 0xAAAAAAAA):
        return False
    run, prev = 0, -1
    for i in range(32):
        b = (aa >> i) & 1
        run = run + 1 if b == prev else 1
        prev = b
        if run > 6:
            return False
    return True


def _bits(y, ofs):
    """Hard bits at every integer sample phase: discriminator integrated over one symbol, threshold mid-way between
    its 10th / 90th percentiles over the samples >= 0.3 x the peak amplitude (bredr.try_decode uses all samples; the
    noise in the -10 us lead-in of a short burst swamped them); phases in order of eye opening."""
    sps = ofs / RATE
    z = np.asarray(y).astype(np.complex128)
    f = np.fft.fftfreq(len(z), 1 / ofs)
    z = np.fft.ifft(np.fft.fft(z) * (np.abs(f) <= FILTER_HZ))
    d = np.angle(z[1:] * np.conj(z[:-1]))
    k = max(1, int(round(sps)))
    c = np.concatenate([[0.0], np.cumsum(d)])
    v = (c[k:] - c[:-k]) / k
    a = np.abs(z[1:])
    on = (a >= 0.3 * a.max())[k - 1:][:len(v)]       # the burst itself: noise around it gives wild phase steps
    srt = np.sort(v[on] if on.sum() >= 8 * k else v)
    thr = 0.5 * (float(srt[int(0.1 * len(srt))]) + float(srt[int(0.9 * len(srt))]))
    n = int((len(v) - sps) / sps)
    phases = []
    for ph in range(int(sps)):
        idx = (ph + np.arange(n) * sps).astype(int)
        eye = float(np.mean(np.abs(v[idx] - thr)[on[idx]])) if on[idx].any() else 0.0
        phases.append((-eye, ph, (v[idx] > thr).astype(np.uint8)))
    for _, ph, b in sorted(phases, key=lambda t: (t[0], t[1])):   # widest eye opening first
        yield ph, b


def try_decode(y, ofs: float, ch: int) -> dict | None:
    """One data-channel packet in the cut burst y (sampled at ofs), or None. The first preamble + access address
    position (any sample phase) whose de-whitened header length makes the packet end with the burst."""
    sps = ofs / RATE
    if len(y) < 80 * sps or not 0 <= ch <= 36:
        return None
    for ph, b in _bits(y, ofs):
        n = len(b)
        for p in range(PRE_BITS, min(MAX_LEAD_BITS, n - 72)):
            pre = b[p - PRE_BITS:p]
            if np.any(pre[1:] == pre[:-1]) or b[p - 1] == b[p]:
                continue
            aa = int(sum(int(b[p + i]) << i for i in range(32)))
            if not _aa_ok(aa):
                continue
            rest = dewhiten(b[p + 32:], ch)
            llid = int(rest[0]) | (int(rest[1]) << 1)
            ln = int(sum(int(rest[8 + i]) << i for i in range(8)))
            m = 16 + 8 * ln
            tail = len(rest) - (m + 24)
            if llid == 0 or (ln == 0 and llid != 1) or not TAIL_BITS[0] <= tail <= TAIL_BITS[1]:
                continue
            pdu = rest[:m]
            hdr = [int(v) for v in pdu[:16]]
            crc = rest[m:m + 24].copy()
            alt = crc.copy()
            alt[23] ^= 1                                  # the last bit sits in the ramp-down
            return dict(protocol="Bluetooth LE connection", aa=f"{aa:08X}", channel_index=ch,
                        crc_init_hex=f"{crc_init(pdu, crc):06X}", crc_init_alt_hex=f"{crc_init(pdu, alt):06X}",
                        crc_ok=False, data_channel=True,
                        llid=llid, llid_name=LLID_NAME[llid], nesn=hdr[2], sn=hdr[3], md=hdr[4], pdu_len=ln,
                        pdu_hex=bytes(int(sum(int(pdu[8 * j + i]) << i for i in range(8))) for j in range(m // 8)).hex(),
                        t_offset_us=round((ph + (p - PRE_BITS) * sps) / ofs * 1e6, 2))
    return None


def verify_links(decs):
    """decs: try_decode results (None allowed). Per access address, the CRCInit shared by the most packets of distinct
    content (each packet offers its init as read and with the last CRC bit flipped: the ramp-down can flip it); with
    >= MIN_VERIFIED such packets they get crc_ok, that crc_init_hex, crc_last_bit_fixed and link_packets."""
    out = [dict(d) if d else None for d in decs]
    by_aa = {}
    for i, d in enumerate(decs):
        if d:
            by_aa.setdefault(d["aa"], []).append(i)
    for idx in by_aa.values():
        cand = {}
        for key in ("crc_init_hex", "crc_init_alt_hex"):          # inits as read first: they win ties
            for i in idx:
                cand.setdefault(decs[i][key], set()).add(decs[i]["pdu_hex"])
        v, pdus = max(cand.items(), key=lambda kv: len(kv[1]))     # first value reached on ties
        if len(pdus) < MIN_VERIFIED:
            continue
        hit = [i for i in idx if v in (decs[i]["crc_init_hex"], decs[i]["crc_init_alt_hex"])]
        for i in hit:
            out[i].update(crc_ok=True, crc="CRC-24 (0x00065B), CRCInit recovered", crc_init_hex=v,
                          crc_last_bit_fixed=decs[i]["crc_init_hex"] != v, link_packets=len(hit))
    for o in out:
        if o:
            o.pop("crc_init_alt_hex", None)
    return out
