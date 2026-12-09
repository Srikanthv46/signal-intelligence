"""Reference for tests/unit/test_rx_dsss_link.cpp: receivers.dsss_link.analyse on synthetic boxes (research, PLAN I1).

mix.cf32 (2^17 samples at 61.44 MSps, fc 4.6 GHz): BPSK rect 5 Mchip/s at +18 MHz, QPSK RRC 2.5 Mchip/s at -20 MHz
(6 dB), MSK 2 Mchip/s at +3 MHz (refused: two-tone), CP-OFDM 6 MHz at -8 MHz (refused: envelope).
burst.cf32 (2^18 samples): 16-QAM RRC 10 Mchip/s at 0 Hz, 1 ms on every 2 ms, analysed on its bursts.

Run: nice -n 19 .venv/bin/python c++/tests/vectors/dsss_link/gen_dsss_link.py"""
import json
from pathlib import Path

import numpy as np

from spectrum_intel.core.dsp import Channelizer
from spectrum_intel.receivers.dsss_link import analyse
from spectrum_intel.receivers.dsss_link import synth as S

HERE = Path(__file__).resolve().parent
FC = 4.6e9
n1, n2 = 2 ** 17, 2 ** 18
mix = (S.psk(5e6, "bpsk", "rect", 0, 15, 18e6, seed=11, n=n1) + S.psk(2.5e6, "qpsk", "rrc", 0.35, 6, -20e6, seed=12, n=n1)
       + S.msk(2e6, 20, 3e6, seed=13, n=n1) + S.ofdm(6e6, 15e3, 15, -8e6, seed=14, n=n1)) / 2
mix = mix.astype(np.complex64)
on = S.burst_mask(1e-3, 2e-3, n=n2, t0=0.3e-3)
burst = S.psk(10e6, "qam16", "rrc", 0.35, 18, 0.0, seed=15, n=n2, on=on).astype(np.complex64)
mix.tofile(HERE / "mix.cf32")
burst.tofile(HERE / "burst.cf32")
cases = []
for name, x, f0, f1, bursts in (("bpsk_rect_5M", mix, 13.5e6, 22.5e6, []),
                                ("qpsk_rrc_2M5", mix, -21.5e6, -18.5e6, []),
                                ("msk_2M", mix, 1.8e6, 4.2e6, []),
                                ("ofdm_6M", mix, -11e6, -5e6, []),
                                ("qam16_bursts", burst, -6.5e6, 6.5e6,
                                 [(0.3e-3 + k * 2e-3, 1.3e-3 + k * 2e-3) for k in range(2)])):
    r = analyse(Channelizer(x, S.FS, FC), FC + f0, FC + f1, bursts)
    cases.append(dict(name=name, file="mix.cf32" if x is mix else "burst.cf32", f0=FC + f0, f1=FC + f1,
                      bursts=[list(b) for b in bursts], out=r))
    print(name, r["class"], r.get("chip_rate_mcps"), r.get("modulation"), r.get("why", ""))
(HERE / "ref.json").write_text(json.dumps(dict(fs=S.FS, fc=FC, cases=cases), indent=1))
