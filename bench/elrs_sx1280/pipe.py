"""rc_link pipeline on captures: every ExpressLRS emission with its decode, role and link summary (bench 2026-12-21)."""
import sys, json
import numpy as np
from spectrum_intel.io import sigmf
from spectrum_intel.receivers.rc_link import detector as D
from spectrum_intel.receivers.rc_link.plugin import PLUGINS
for path in sys.argv[1:]:
    c = sigmf.load(path); x = np.asarray(c.iq, np.complex64)
    em = [e for e in D.detect(x, c.fs, c.fc) if 'elrs' in e.label]
    print(path.split('/')[-1])
    for e in em:
        d = e.decoded or {}
        print(f"  {e.start_us/1e3:7.3f} ms {e.center_mhz:9.3f} {e.label:28s} snr {e.snr_db:5.1f} syms {e.features.get('payload_syms')}",
              {k: d.get(k) for k in ('ota', 'packet_type', 'crc_ok', 'crc_basis', 'role', 'role_certainty') if k in d})
    if em:
        f = PLUGINS[0].summarise(em, None)['fields']
        print('  link:', json.dumps(f.get('elrs_link'), default=str)[:400])
