# TPC gain (pad by pad)

Pad gain (TPCPRM type0 p1, CDeltaE = (adc - p0) * p1) so that the MIP pion cluster dE MPV of every pad is 200, from DstTPCK18HelixTracking.

Final parameters: `TPCParam_e72_run<first>_<last>` (2025: s5 = r0, 2026 Nov: s2), conf `analyzer_e72_calib_<first>_<last>_r0.conf`.

- `physics-padgain-k18.cc`: MIP cluster dE per pad of one run (|p| window, default 0.20-1.00 GeV/c; MIP pions 0.35-0.58)
- `gain-group.cc`: combined MPV per pad of a set of runs (txt: padid layer row entries mpv mpv_err)
- `gain-update.py` (2025 s4), `gain-update-iter.py` (2025 s5, 2026 s2): new gain from the measured MPV
- `gain-map-draw.cc`: per set of runs a pad map and MPV vs pad id
  - `result/gain-mpv-2025.pdf`: MIP pions with the final 2025 gain, all 31 runs and per init (input `result/mpv-2025/`)
  - `result/gain-mpv-2026.pdf`: MIP pions with the final 2026 Nov gain, all 20 runs and per init (input `result/mpv-2026/`)
- `gain-map-compare.cc`: `result/gain-map-2025-2026.pdf`, gain p1 of all pads, 2025 vs 2026 Nov

PDF and ROOT files are in `/gpfs/group/had/sks/Users/haein/data/JPARC2025Nov_root/gain/` (linked here).
