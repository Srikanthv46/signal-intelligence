#!/usr/bin/env python3
"""Run a command in a machine-wide slot, so parallel sessions / agents do not overload the 8 GB machine.

    .venv/bin/python bench/lowsnr/slot.py heavy -- <cmd ...>   # data runs (sweeps, parity, regress): 2 at a time
    .venv/bin/python bench/lowsnr/slot.py build -- <cmd ...>   # C++ builds (ninja on c++/build): 1 at a time

The command runs under nice -n 19. Waits (polling every 5 s) until a slot is free; prints when it starts.
"""
import fcntl
import os
import subprocess
import sys
import time

LOCKDIR = "/private/tmp/si_slots"
SLOTS = {"heavy": 2, "build": 1}


def main():
    kind = sys.argv[1]
    cmd = sys.argv[sys.argv.index("--") + 1:]
    os.makedirs(LOCKDIR, exist_ok=True)
    waited = False
    while True:
        for i in range(SLOTS[kind]):
            f = open(f"{LOCKDIR}/{kind}{i}.lock", "w")
            try:
                fcntl.flock(f, fcntl.LOCK_EX | fcntl.LOCK_NB)
            except BlockingIOError:
                f.close()
                continue
            print(f"[slot {kind}{i}] start{' (after waiting)' if waited else ''}", flush=True)
            rc = subprocess.call(["nice", "-n", "19"] + cmd)
            f.close()
            sys.exit(rc)
        waited = True
        time.sleep(5)


if __name__ == "__main__":
    main()
