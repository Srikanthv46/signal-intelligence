"""Single-carrier PSK / DSSS data-link receiver (research, PLAN I1).

    analyse(ch, f0, f1, bursts=None) -> dict      measurements + "class": "psk_dsss" | None (+ "why")
    synth                                          synthetic PSK / DSSS links and look-alikes (tests)

Depends on spectrum_intel.core only. See README.md.
"""
from .detector import analyse  # noqa: F401
