"""Reference vectors for modes.demod_lowsnr (C++ test test_rx_adsb.cpp, "adsb: low-SNR demod"):

  lowsnr.json        frames of demod_lowsnr on the slice of testdata/adsb/real_1090_commb.cf32 (Channelizer,
                     1090 MHz +-2 MHz at 8 MSps) and on synth_9db.cf32
  synth_9db.cf32     synthetic DF17 frames (real hexes) at a pulse SNR of 9 dB in 2 MHz, 2^18 samples at 8 MSps

Run: .venv/bin/python c++/tests/vectors/adsb/gen_lowsnr.py
"""
import json
import sys
from pathlib import Path

import numpy as np

HERE = Path(__file__).resolve().parent
REPO = HERE.parents[3]
sys.path.insert(0, str(REPO / "python"))
sys.path.insert(0, str(REPO / "python" / "tests"))
from spectrum_intel.core.dsp import Channelizer  # noqa: E402
from spectrum_intel.receivers.adsb import modes  # noqa: E402
from test_adsb_lowsnr import _block  # noqa: E402

meta = json.loads((REPO / "testdata/adsb/real_1090_commb.json").read_text())
x = np.fromfile(REPO / "testdata/adsb/real_1090_commb.cf32", np.complex64)
y, _ = Channelizer(x, meta["fs"], meta["fc"]).slice(modes.F_ADSB, 2e6, modes.FS)
real = modes.demod_lowsnr(y)
s, sent = _block(9.0, np.random.default_rng(11), n=1 << 18)
s.tofile(HERE / "synth_9db.cf32")
synth = modes.demod_lowsnr(s)
(HERE / "lowsnr.json").write_text(json.dumps({"real": real, "synth": synth, "synth_sent": sent}, indent=1))
print(len(real), "real frames;", len(synth), "of", len(sent), "synthetic")
