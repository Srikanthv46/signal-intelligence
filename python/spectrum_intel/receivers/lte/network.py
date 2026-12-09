"""LTE cell system information -> operator and network-integrity checks (fake base station / IMSI-catcher
indicators) for one block. Cross-block indicators (a known EARFCN + PCI suddenly with another TAC / cell identity /
PLMN) are raised by spectrum_intel.api.EmitterTracker (`changes`).

Operator names: public MCC-MNC listings for India (ITU-T E.212 allocations to MCC 404 / 405; licence-area codes of
merged operators carry today's brand). A code not in the table is reported as such, never guessed."""
from __future__ import annotations

def _codes(mcc, *spans):
    out = set()
    for s in spans:
        a, b = (s, s) if isinstance(s, int) else s
        out.update(range(a, b + 1))
    return {(mcc, m) for m in out}


OPERATORS = {
    "Jio": _codes(405, 840, (854, 874)),
    "Airtel": _codes(404, 2, 3, 10, 16, 31, 40, 45, 49, 70, 90, (92, 98)) | _codes(405, (51, 56)),
    "Vi (Vodafone Idea)": _codes(404, 1, 4, 5, 7, 11, 12, 13, 14, 15, 19, 20, 22, 24, 27, 30, 43, 44, 46, 56, 60, 78,
                                 82, 84, 86, 87, 88, 89)
                          | _codes(405, 66, 67, 70, (750, 756), 799, (845, 846), (848, 853)),
    "BSNL": _codes(404, 34, 38, 51, 53, 54, 55, 57, 58, 59, 62, 64, 66, (71, 77), 79, 80, 81),
    "MTNL": _codes(404, 68, 69),
}
INDIA_MCC = ("404", "405")
TAC_RESERVED = (0x0000, 0xFFFE)            # 3GPP TS 23.003 section 19.4.2.3: not to be used by a cell


def operator(mcc: str, mnc: str) -> str | None:
    try:
        key = (int(mcc), int(mnc))
    except (TypeError, ValueError):
        return None
    return next((name for name, codes in OPERATORS.items() if key in codes), None)


def checks(sib1: dict, band: str | None) -> list[dict]:
    """Integrity checks on one decoded SIB1. Each: {check, result: ok | anomaly | info, detail}."""
    out = []
    plmns = sib1.get("plmn_identity_list") or []
    for p in plmns:
        mcc, mnc = str(p.get("mcc")), str(p.get("mnc"))
        op = operator(mcc, mnc)
        if mcc not in INDIA_MCC:
            out.append(dict(check="plmn_country", result="anomaly",
                            detail=f"PLMN {mcc}-{mnc}: MCC {mcc} is not India's (404 / 405); a cell in India "
                                   f"broadcasting a foreign network code is a fake base station indicator"))
        elif op is None:
            out.append(dict(check="plmn_allocated", result="anomaly",
                            detail=f"PLMN {mcc}-{mnc} is not a public operator code in the table (MCC 404 / 405): "
                                   f"a private / captive network (e.g. railway LTE in 700 MHz), a test cell or a "
                                   f"fake base station; check against the licensed networks of the area"))
        else:
            out.append(dict(check="plmn_allocated", result="ok", detail=f"PLMN {mcc}-{mnc} = {op}"))
    if band and band.startswith("B") and sib1.get("freq_band_indicator") is not None:
        fb = int(sib1["freq_band_indicator"])
        same = band[1:] == str(fb)
        out.append(dict(check="band_indicator", result="ok" if same else "anomaly",
                        detail=f"SIB1 freqBandIndicator {fb} vs band {band} of the carrier's EARFCN"))
    tac = sib1.get("tracking_area_code")
    if tac is not None and tac in TAC_RESERVED:
        out.append(dict(check="tac_reserved", result="anomaly", detail=f"TAC {tac:#06x} is reserved (TS 23.003)"))
    if sib1.get("cell_barred") == "barred":
        out.append(dict(check="cell_barred", result="info", detail="cell barred: phones do not camp on it"))
    if any(p.get("cellReservedForOperatorUse") for p in plmns):
        out.append(dict(check="reserved_for_operator", result="info", detail="cell reserved for operator use"))
    return out
