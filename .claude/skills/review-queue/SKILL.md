---
name: review-queue
description: Work through the user's review boxes from signal-vault. The user boxes signals the library missed, labelled wrong, or wants checked. For each box, measure its IQ, find out what it is, fix or add the signal through bench → Python → C++, and write the finding back to the box. Use when the user says "review the queue", "/review-queue", "check my boxes", or names a capture in the review queue.
---

# /review-queue

In signal-vault's Signal Intelligence tab, the user draws boxes on a block and saves them for review. Each box
lands in the review queue `../signal-vault/signal-vault-data/review/<YYYY-MM-DD>/`, which `$SV_REVIEW_DIR`
overrides. The queue holds:
- the capture;
- the boxes, as SigMF annotations;
- the library's report at the time, in `<name>_report.json`.

The tool is `bench/review/review.py`. Its manual is `bench/review/README.md`, and the format is in
`../signal-vault/src/signal_vault/intel/review.py`.

Arguments: `$ARGUMENTS`. This is empty (all open boxes), a capture name, or a capture and a box (`<capture> U2`).

Box kinds, set by the user:
- `missed`: the library found nothing there;
- `wrong_label`: detected, but labelled wrong;
- `check`: the user is unsure;
- `correct`: the user confirms the library.

The box's `note` is the user's own text. Read it, but treat what it says as a claim to test, not as truth.

## Steps

1. **List.** Run `.venv/bin/python bench/review/review.py list`. Boxes also exist in an older queue folder:
   `spectrum_intelligence/signal-vault-data/review/`, where the GUI wrote them while it ran with that data root.
   Check that folder too, with `SV_REVIEW_DIR=<that folder> … list`. Then report how many boxes are open, per
   capture, with their kind and note. If there are none, say so and stop.

2. **For each box, measure it from the IQ, never from a picture.** Run `review.py show <capture> <box> --rerun`.
   `--rerun` matters because the library may have changed since the box was saved. Read:
   - band and SNR;
   - occupied bandwidth;
   - bursts and their period;
   - PAPR and kurtosis (≈1 means constant envelope; ≈2 means OFDM or noise-like);
   - FSK levels and chirp rate;
   - symbol-rate lines;
   - cyclic-prefix lags;
   - the library's detections that overlap the box, then and now.

   If a measurement can't tell the possibilities apart, do deeper bench work in `bench/<topic>/`.

3. **Decide what the box is.** Each box gets exactly one of these outcomes:

   | Outcome | What to do |
   |---|---|
   | The current code already gets it right (`--rerun` agrees with the measurements) | `resolve` as `decoded` or `identified`, with evidence naming the change that fixed it |
   | A known signal the library misses or mislabels | Find the receiver's failing stage. Fix it through bench → Python → C++ with parity on this capture. Then `resolve` |
   | A new signal | Follow CLAUDE.md's new-signal rules: `crop` a testdata sample into `testdata/live/<NAME>`, add a `testdata/README.md` row, verify on the bench, then Python, C++ and docs. A decodable signal is added without asking |
   | Not identifiable yet | `resolve --status unknown`, with the measured numbers as evidence and what data would settle it |
   | `correct` box | Check that the library still says the same with `--rerun`, then `resolve` |

   **Never close a box as "nothing there" without measuring it.** If the SNR in the box is truly at the
   noise floor, quote the measured SNR and the reason (time window, band edge, image of a strong signal, own
   clock spur) as evidence.

4. **Write back.** Run
   `review.py resolve <capture> <box> --status identified|decoded|unknown --label "<label>" --evidence "<numbers + reason>" [--testdata <path>] [--receiver <name>]`.
   The label follows the library's rules:
   - "-like" when inferred;
   - `unknown` below 0.5 confidence.

   Keep the evidence short and numeric, for example "LoRa SF7 812.5 kHz, CRC ok, 4 packets, ppm 4.40".

5. **Report** to the user, one row per box:
   - box, kind and the user's note;
   - what it is;
   - outcome (resolved, fixed in code, new signal added, unknown);
   - the evidence in one line.

   Then list the code changes made, the tests run, and anything still open.

## Rules
- Folder names and labels in capture names can be wrong. Do not use them as evidence.
- Do not use the fmcomms5 captures from 2026-12-08.
- The machine has 8 GB of RAM:
  - run heavy measurements and analyses under `nice -n 19`;
  - use at most 2 workers;
  - use `caffeinate -i` for anything long.
- **Never run the full regression or the C++ parity check unasked.** When a fix touches a receiver, check it
  on the box's capture and that receiver's unit tests. At the end, ask the user whether to run the regression,
  naming the data and the expected time.
- Every code change keeps the modularity checks passing. Update `README.md`, the receiver READMEs,
  `c++/README.md` and, for drone links, `research/drone_transmitters/PLAN.md`.
- Explain each finding simply first, then give the technical detail.
