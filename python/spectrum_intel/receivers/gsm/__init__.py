"""GSM receiver: BCCH carriers (FCCH tone, SCH: differential GMSK, Viterbi, CRC-10 -> BSIC, FN) and uplink normal
bursts (training sequence by coherent GMSK correlation).

    find_fcch(y) / find_fcch_cfo(y, max_cfo) -> (start, cfo, score); demod_sch(y, start) -> soft bits; viterbi(soft);
    crc10_ok(bits25, par10); sch_fields(bits25)          y at sch.OFS (= 4 x 270.833 kSps)
    uplink.tsc_match(y, ofs, t_center, span, cfo_max) -> dict(tsc, corr, runner_up, t_s, cfo_hz); uplink.ul_arfcn(f)

Depends on spectrum_intel.core only. See README.md.
"""
from .sch import (GSM_BANDS, OFS, crc10_ok, demod_sch, demod_sch_mlse, find_fcch, find_fcch_cfo,  # noqa: F401
                  sch_fields, viterbi)
from .uplink import TSC, tsc_match, ul_arfcn  # noqa: F401
