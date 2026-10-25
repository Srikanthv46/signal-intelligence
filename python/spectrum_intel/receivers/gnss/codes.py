"""Ranging codes (research/signal_gaps/02_gnss.md sections 1, 3-5). Depends on numpy only.

- GPS L1 C/A (IS-GPS-200): G1 = 1 + x^3 + x^10, G2 = 1 + x^2 + x^3 + x^6 + x^8 + x^9 + x^10, both all ones at the
  epoch; chip = G1 stage 10 xor (G2 stage s1 xor s2).
- NavIC L5 SPS (ISRO IRNSS SIS ICD 1.1): the same two registers, G1 all ones, G2 loaded with the PRN's initial state
  (its first character in stage 10); chip = G1 stage 10 xor G2 stage 10.
- BeiDou B1I (BDS-SIS-ICD-B1I-3.0): 11-stage G1 = 1+X+X7+X8+X9+X10+X11, G2 = 1+X+X2+X3+X4+X5+X8+X9+X11, both
  01010101010 (stages 1..11); chip = G1 stage 11 xor (the PRN's G2 stages); the 2047-chip Gold code without its last
  chip (2046 chips at 2.046 Mcps).
- GLONASS L1OF (ICD 5.1): 9-stage m-sequence 1 + x^5 + x^9, all ones, output from stage 7; 511 chips at 0.511 Mcps,
  the same code on every FDMA channel f_k = 1602 + 0.5625 k MHz, k = -7..+6.
Every register shifts toward the higher stages; the feedback enters stage 1."""
from __future__ import annotations

import numpy as np

CHIPS = 1023
RATE = 1.023e6
F_L1 = 1575.42e6
# PRN -> G2 phase-selector taps (Table 3-Ia), PRN 1-32 (the operational constellation)
G2_TAPS = {1: (2, 6), 2: (3, 7), 3: (4, 8), 4: (5, 9), 5: (1, 9), 6: (2, 10), 7: (1, 8), 8: (2, 9), 9: (3, 10),
           10: (2, 3), 11: (3, 4), 12: (5, 6), 13: (6, 7), 14: (7, 8), 15: (8, 9), 16: (9, 10), 17: (1, 4),
           18: (2, 5), 19: (3, 6), 20: (4, 7), 21: (5, 8), 22: (6, 9), 23: (1, 3), 24: (4, 6), 25: (5, 7),
           26: (6, 8), 27: (7, 9), 28: (8, 10), 29: (1, 6), 30: (2, 7), 31: (3, 8), 32: (4, 9)}
# first 10 chips in octal (ICD self-test column), PRN 1-32
FIRST10 = {1: 0o1440, 2: 0o1620, 3: 0o1710, 4: 0o1744, 5: 0o1133, 6: 0o1455, 7: 0o1131, 8: 0o1454, 9: 0o1626,
           10: 0o1504, 11: 0o1642, 12: 0o1750, 13: 0o1764, 14: 0o1772, 15: 0o1775, 16: 0o1776, 17: 0o1156,
           18: 0o1467, 19: 0o1633, 20: 0o1715, 21: 0o1746, 22: 0o1763, 23: 0o1063, 24: 0o1706, 25: 0o1743,
           26: 0o1761, 27: 0o1770, 28: 0o1774, 29: 0o1127, 30: 0o1453, 31: 0o1625, 32: 0o1712}


def ca_code(prn: int) -> np.ndarray:
    """The 1023 chips of a PRN as 0/1 (uint8), first chip first."""
    s1, s2 = G2_TAPS[prn]
    g1 = [1] * 10
    g2 = [1] * 10
    out = np.zeros(CHIPS, np.uint8)
    for n in range(CHIPS):
        out[n] = g1[9] ^ g2[s1 - 1] ^ g2[s2 - 1]
        f1 = g1[2] ^ g1[9]
        f2 = g2[1] ^ g2[2] ^ g2[5] ^ g2[7] ^ g2[8] ^ g2[9]
        g1 = [f1] + g1[:9]
        g2 = [f2] + g2[:9]
    return out


def first10_octal(prn: int) -> int:
    c = ca_code(prn)[:10]
    return int("".join(map(str, c)), 2)


# ------------------------------------------------------------------ NavIC L5 SPS (ICD Table 7, PRN 1-14)
F_NAVIC_L5 = 1176.45e6
NAVIC_L5_G2 = {1: "1110100111", 2: "0000100110", 3: "1000110100", 4: "0101110010", 5: "1110110000", 6: "0001101011",
               7: "0000010100", 8: "0100110000", 9: "0010011000", 10: "1101100100", 11: "0001001100",
               12: "1101111100", 13: "1011010010", 14: "0111101010"}
NAVIC_L5_FIRST10 = {1: 0o0130, 2: 0o1731, 3: 0o0713, 4: 0o1215, 5: 0o0117, 6: 0o1624, 7: 0o1753, 8: 0o1317,
                    9: 0o1547, 10: 0o0233, 11: 0o1663, 12: 0o0203, 13: 0o0455, 14: 0o1025}


def navic_l5_code(prn: int) -> np.ndarray:
    g1 = [1] * 10
    st = NAVIC_L5_G2[prn]
    g2 = [int(c) for c in reversed(st)]            # the string's first character in stage 10 (index 9)
    out = np.zeros(CHIPS, np.uint8)
    for n in range(CHIPS):
        out[n] = g1[9] ^ g2[9]
        f1 = g1[2] ^ g1[9]
        f2 = g2[1] ^ g2[2] ^ g2[5] ^ g2[7] ^ g2[8] ^ g2[9]
        g1 = [f1] + g1[:9]
        g2 = [f2] + g2[:9]
    return out


# ------------------------------------------------------------------ BeiDou B1I (ICD Table 4-1, PRN 1-63)
F_B1I = 1561.098e6
B1I_CHIPS = 2046
B1I_RATE = 2.046e6
B1I_GEO = {1, 2, 3, 4, 5, 59, 60, 61, 62, 63}
B1I_TAPS = {1: (1, 3), 2: (1, 4), 3: (1, 5), 4: (1, 6), 5: (1, 8), 6: (1, 9), 7: (1, 10), 8: (1, 11), 9: (2, 7),
            10: (3, 4), 11: (3, 5), 12: (3, 6), 13: (3, 8), 14: (3, 9), 15: (3, 10), 16: (3, 11), 17: (4, 5),
            18: (4, 6), 19: (4, 8), 20: (4, 9), 21: (4, 10), 22: (4, 11), 23: (5, 6), 24: (5, 8), 25: (5, 9),
            26: (5, 10), 27: (5, 11), 28: (6, 8), 29: (6, 9), 30: (6, 10), 31: (6, 11), 32: (8, 9), 33: (8, 10),
            34: (8, 11), 35: (9, 10), 36: (9, 11), 37: (10, 11), 38: (1, 2, 7), 39: (1, 3, 4), 40: (1, 3, 6),
            41: (1, 3, 8), 42: (1, 3, 10), 43: (1, 3, 11), 44: (1, 4, 5), 45: (1, 4, 9), 46: (1, 5, 6),
            47: (1, 5, 8), 48: (1, 5, 10), 49: (1, 5, 11), 50: (1, 6, 9), 51: (1, 8, 9), 52: (1, 9, 10),
            53: (1, 9, 11), 54: (2, 3, 7), 55: (2, 5, 7), 56: (2, 7, 9), 57: (3, 4, 5), 58: (3, 4, 9),
            59: (3, 5, 6), 60: (3, 5, 8), 61: (3, 5, 10), 62: (3, 5, 11), 63: (3, 6, 9)}
B1I_NH = [int(c) for c in "00000100110101001110"]       # D1 (MEO / IGSO) Neumann-Hoffman code, 1 kbit/s


def b1i_code(prn: int) -> np.ndarray:
    g1 = [int(c) for c in "01010101010"]               # index 0 = stage 1
    g2 = list(g1)
    taps = B1I_TAPS[prn]
    out = np.zeros(B1I_CHIPS, np.uint8)
    for n in range(B1I_CHIPS):
        o = g1[10]
        for t in taps:
            o ^= g2[t - 1]
        out[n] = o
        f1 = g1[0] ^ g1[6] ^ g1[7] ^ g1[8] ^ g1[9] ^ g1[10]
        f2 = g2[0] ^ g2[1] ^ g2[2] ^ g2[3] ^ g2[4] ^ g2[7] ^ g2[8] ^ g2[10]
        g1 = [f1] + g1[:10]
        g2 = [f2] + g2[:10]
    return out


# ------------------------------------------------------------------ GLONASS L1OF
F_GLO_L1 = 1602e6
GLO_STEP = 0.5625e6
GLO_CHANNELS = list(range(-7, 7))
GLO_CHIPS = 511
GLO_RATE = 0.511e6


def glonass_code() -> np.ndarray:
    s = [1] * 9                                        # index 0 = stage 1
    out = np.zeros(GLO_CHIPS, np.uint8)
    for n in range(GLO_CHIPS):
        out[n] = s[6]
        f = s[4] ^ s[8]
        s = [f] + s[:8]
    return out
