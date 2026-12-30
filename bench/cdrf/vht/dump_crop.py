"""Print IP/UDP headers of every FCS-valid VHT MPDU in a SigMF block (bench)."""
import sys
sys.path.insert(0, __file__.rsplit("/", 1)[0])
import vht_bench as V
from spectrum_intel.io import sigmf
from spectrum_intel.receivers.wifi import ofdm_rx as W
c = sigmf.load(sys.argv[1])
for pk in W.WifiDetector(c.fs, c.fc).run(c.iq):
    e = pk.extra
    if pk.fmt != "VHT" or e.get("nsts_su") != 1 or not e.get("ldpc"):
        continue
    rx = e["_rx"]
    r = V.decode_vht(rx[0], pk.mcs, pk.lsig_length, e.get("short_gi"), 0, 0, rx[1], rx[2])
    for s in r["subframes"]:
        if not s["fcs_ok"]:
            continue
        b = bytes.fromhex(s["mpdu_hex"]); ip = b[34:]
        ihl = (ip[0] & 15) * 4; fl = int.from_bytes(ip[6:8], "big")
        print(round(pk.start_us), "seq", int.from_bytes(b[22:24], "little") >> 4, "ip id", ip[4:6].hex(), "MF", fl >> 13 & 1,
              "off", (fl & 0x1fff) * 8, "proto", ip[9], ".".join(map(str, ip[12:16])), "->", ".".join(map(str, ip[16:20])),
              "payload", ip[ihl:ihl + 48].hex())
