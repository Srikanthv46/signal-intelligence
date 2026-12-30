"""Walksnail/Artosyn bank interleaver as a formula (bench, 2026-12-10).

Structure found by analysing the reference gather table (mh1412, no licence, oracle only):
  coded bit g of a bank (48 words x 2304 bits back to back)
  u = g // 768, j = g % 768            768-bit unit = 8 QC blocks of Z = 96
  p = P[j]                             residual 768-permutation (tone*bps + lane), the only table left
  t = u*(768//bps) + p//bps            tone sequence number in the bank
  v = t % 192
  q = 192*((off + t//192 + 27*v) % 96) + v      tiles of 192 tones, step 5185 = 27*192 + 1 (mod 18432)
  row = q // 1536, data_carrier = 1535 - q % 1536
  flat = (row*1536 + data_carrier)*bps + lane
bps 6 / off 40 for the 64-QAM profile (bps 4 / off 48 for the 16-QAM one). P is still measured from the oracle table;
replacing it by our own measurement (LDPC parity on our captures) is open.
"""
import gzip, json
import numpy as np

def tone_slot(t, off):
    v = t % 192
    return 192*((off + t//192 + 27*v) % 96) + v

def build_map(P, bps=6, off=40, nbits=110592):
    g = np.arange(nbits)
    u, j = g // 768, g % 768
    p = np.asarray(P)[j]
    t = u*(768//bps) + p//bps
    q = tone_slot(t, off)
    row, dc = q // 1536, 1535 - q % 1536
    return (row*1536 + dc)*bps + p % bps

def residual_from_map(m, bps=6, off=40):
    """Invert the formula on the first 768 entries (unit 0) of a reference map."""
    m = np.asarray(m[:768])
    lane, tone = m % bps, m // bps
    row, dc = tone // 1536, tone % 1536
    q = row*1536 + (1535 - dc)
    v = q % 192
    T = (q//192 - off - 27*v) % 96
    return (192*T + v)*bps + lane

def load_P(oracle_json_gz, key="mcs10", bps=6, off=40):
    ref = np.asarray(json.load(gzip.open(oracle_json_gz, "rt"))[key]["map"])
    P = residual_from_map(ref, bps, off)
    assert np.array_equal(build_map(P, bps, off, len(ref)), ref), "formula does not reproduce the reference map"
    return P
