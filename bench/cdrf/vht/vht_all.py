"""Every FCS-valid MPDU of 1-SS VHT PPDUs over a whole CDRF .dat -> jsonl (bench).
usage: vht_all.py <file.dat> <fc_hz> <first block> <last block> <out.jsonl> [scale]   (2^21-sample blocks, 20 MSps)"""
import sys, json, time
import numpy as np
sys.path.insert(0, __file__.rsplit("/", 1)[0])
import vht_bench as V
from spectrum_intel.receivers.wifi import ofdm_rx as W

F, fc, k0, k1, outp = sys.argv[1], float(sys.argv[2]), int(sys.argv[3]), int(sys.argv[4]), sys.argv[5]
SCALE = float(sys.argv[6]) if len(sys.argv) > 6 else 1.0          # the ci16 scale of a crop: the detector expects ADC-count levels
x = np.memmap(F, dtype=np.complex64, mode="r"); B = 1 << 21; t0 = time.time()
with open(outp, "a") as out:
    for k in range(k0, min(k1, len(x) // B)):
        n_p = n_ok = 0
        for pk in W.WifiDetector(20e6, fc).run(SCALE * np.asarray(x[k * B:(k + 1) * B])):
            e = pk.extra
            if pk.fmt != "VHT" or e.get("nsts_su") != 1 or not e.get("ldpc") or pk.mcs > 7:
                continue
            rx = e["_rx"]; n_p += 1
            r = None
            for extra in (0, 1):
                try:
                    r = V.decode_vht(rx[0], pk.mcs, pk.lsig_length, e.get("short_gi"), extra, 0, rx[1], rx[2])
                except Exception:
                    continue
                if r["n_fcs_ok"]:
                    break
            if not r:
                continue
            for s in r["subframes"]:
                if s["fcs_ok"]:
                    n_ok += 1
                    out.write(json.dumps({"k": k, "t_us": round(k * B / 20 + pk.start_us, 1), "mcs": pk.mcs,
                                          "hex": s["mpdu_hex"]}) + "\n")
        out.flush()
        print(k, n_p, n_ok, round(time.time() - t0, 1), flush=True)
