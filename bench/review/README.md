# bench/review — the user's review boxes

The user boxes what the library missed or got wrong on a block in signal-vault's Signal Intelligence tab
("Review boxes": ✎ Draw boxes, ✔ / ✘ on a detection, 💾 Save for review / Next ▶). The block and its boxes land
in the review queue, `../signal-vault/signal-vault-data/review/<YYYY-MM-DD>/` (`$SV_REVIEW_DIR` overrides): the
capture, the boxes as SigMF annotations in its `.sigmf-meta`, and the library's report then as
`<name>_report.json`. Format: `signal_vault/intel/review.py` (signal-vault repo).

## Working a box
```
.venv/bin/python bench/review/review.py list                       # open boxes
.venv/bin/python bench/review/review.py show <capture> U1          # IQ measurements + what the library said
.venv/bin/python bench/review/review.py show <capture> U1 --rerun [--receivers r1,r2]   # current library code
.venv/bin/python bench/review/review.py crop <capture> U1 --name LIVE_<SIGNAL>_<MHz>    # testdata/live sample
.venv/bin/python bench/review/review.py resolve <capture> U1 --status identified|decoded|unknown \
        --label "..." --evidence "..." [--testdata testdata/live/...] [--receiver name]
```
1. `show`: band, SNR over the same band outside the box, 99 % / −10 dB bandwidth, spectral peaks, bursts and their
   spacing, envelope PAPR / kurtosis (constant envelope ≈ 1, OFDM / noise-like ≈ 2), instantaneous-frequency levels
   (FSK) and chirp rate, symbol-rate lines, OFDM cyclic-prefix lags; the library's detections overlapping the box.
2. Identify it from those numbers (and deeper bench work); a new signal follows the library's rules: a testdata
   sample (`crop`, plus a `testdata/README.md` row), bench verification, Python, C++ with parity, docs.
3. `resolve`: the finding goes back into the box; the tab shows it (cyan open, blue identified, green decoded,
   magenta unknown) when the capture is reopened. A user's box is never closed as "nothing there" without
   measuring it (see the boxes' notes).
