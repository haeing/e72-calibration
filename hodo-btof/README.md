# BHT time offsets per run and BH2 walk

btof = BHT CMeanTime − BH2 CTime0.

- **BH2 is the reference.** Its time offsets are not changed; its walk (HDPHC) is refit.
- **BHT time offsets** (HDPRM, BHT TDC p0) are set run by run, so that
  - the kaon btof peak is the same in every BHT segment, and
  - the TRIG-C pion btof peak is at 0.

Time resolution of BHT / BH2 / HTOF (HS off, three counters):
[wiki: Hodoscope-Time-Resolution](https://github.com/haeing/e72-calibration/wiki/Hodoscope-Time-Resolution)
(`htof-three.cc`, `UserBtofHtof.cc`, `result/resolution/hsoff/`).

Data: `/gpfs/group/had/sks/Users/haein/data/JPARC2025Nov_root/hodo-btof/` holds the final
outputs only: `run0NNNN_BtofCheck.root` with the per-run parameters (225 runs),
`run0NNNN_BtofHtof.root` (HS off, 2570/2581/2589) and the PDF files (linked here).

## Parameters

| what | file (analyzer `param/`) | from |
|---|---|---|
| BH2 walk, all runs | `HDPHC/HodoPHCParam_bh2walk` (also `result/walk/`) | `bh2-walk.cc` |
| BHT offsets per run | `HDPRM/HodoParam_btof_run0NNNN` | `make-run-params.py` |
| conf per run | `conf/analyzer_e72_btof_run0NNNN.conf` (r2 conf with these HDPRM and HDPHC) | `make-run-params.py` |

shift(run, BHT seg) = P(period) + S(period, seg) + c(run). The periods are the run lists of
`runs.tsv` (run, beam momentum, run list; all beam times). The table of c(run) is `result/run_offsets_btof.tsv`.

## Why

- **Run-by-run drift:** the kaon btof moves by 0.3–0.5 ns within a run list (saw-tooth;
  BHT moves more than BH2 relative to the trigger). Kaon − pion stays fixed within a beam
  momentum: 715: −5.45, 735: −5.25 / −5.16, 755: −4.92 ns.
- **Pion reference:** the pions of the BAC-vetoed triggers are biased in time (up to −1 ns)
  and their BH2 ADC is not theirs. TRIG-C (no BAC veto) on-time pions are used.
- **BH2 walk:** the old walk left a 0.23 ns slope of the kaon btof against BH2 dE.
  - Refit on the mean time (t_U + t_D)/2, with U and D sharing p0, p1. A fit of each side
    alone takes the hit position along the slab into the walk.
  - Trigger particles only; kaons and TRIG-C pions together.
  - The curves agree between periods within 0.05 ns, so one fit is used.
- **BHT walk:** not refit. The BHT dE (TOT) is the same for pions and kaons.
- **D before run 2373:** the trigger setting changed between 2372 and 2373 (TRIG-D added,
  TRIG-C rate ×4). Before it, the TRIG-C pion is 0.1 ns late relative to the kaons
  (kaon − pion −5.24 vs −5.13 ns). The beam momentum is the same: the K18 kaon δ
  (2.20–2.27 %) and pK18 (0.7429 GeV/c) do not change over 2366–2380, and the D5 field
  is constant. So 735_1–735_3 (and 735_7, too few TRIG-C pions) use D = −5.135 ns, the
  mean of 735_4, 735_5, 735_6 and 735_8.
- **735_8 (3772–3781, Apr 2026):** the BHT timing is off by +2.8 ns (kaon at −2.5,
  pion at +2.8 ns; BH2 MeanTime as in Nov 2025). P = −2.8 ns is applied first
  (`HodoParam_btofpre_735_8`), the BtofCheck is run with it, then S and c as usual.
- **Nov 2026 beamtime (735 MeV/c only):** the BHT timing is off by +2.95 ns and the BH2
  MeanTime is at +1.4 ns, so P = −2.95 ns (`HodoParam_btofpre_n26`) and the on-time
  window is ±2.5 ns (`kOnTime` argument of `bht-offset.cc` and `btof-runcheck.cc`).
  The run lists are N26_735_1–5 in `runs.tsv`; base confs
  `analyzer_e72_calib_*_r0.conf`. D is measured per list where at least 3 runs have a TRIG-C
  pion peak, otherwise the 735 value −5.135 ns.

## Steps

1. `bh2-walk.cc`: BH2 walk from the BtofCheck trees of all periods.
2. `UserBtofCheck.cc` (analyzer `usr/`, `bin/BtofCheck`): tree `btof` with the BHT and BH2
   times, dE and trigger flags. Run with the new BH2 walk.
3. `bht-offset.cc` (per period, odd runs): S(period, seg). Each BHT segment's kaon peak is
   moved to the median, then one shift puts the TRIG-C pion at 0
   (`result/period/offset_<list>.txt`, `.pdf`).
4. `btof-runcheck.cc` (per run): kaon and TRIG-C pion peaks after S.
5. `make-run-params.py`: c(run) = D(period) − K(run); writes the parameters above and
   `runmanager/runlist/btofcheck-btof.yml`.
6. `btof-runsummary.cc`: run-by-run PDF (`result/btof_runs.pdf`).

```
INC='gSystem->AddIncludePath("-I/group/had/sks/Users/haein/work/e72/ana/e72/include")'
root -l -b -q -e "$INC" -e '.L bh2-walk.cc+' \
  -e 'bh2_walk("all.fit", "bh2walk_all", "param/HDPHC/HodoPHCParam_02293", "", "run_offsets.tsv")'
root -l -b -q -e "$INC" -e '.L bht-offset.cc+' \
  -e 'bht_offset("E72Physics_735_2.fit", "offset_735_2", "param/HDPRM/HodoParam_tpchit_test")'
root -l -b -q -e "$INC" -e '.L btof-runcheck.cc+' \
  -e 'btof_runcheck("run02290_BtofCheck.root", "offset_735_2.txt", "chk/run02290.chk")'
python3 make-run-params.py btof <offsetDir> chk <out> param/HDPRM/HodoParam_tpchit_test HodoPHCParam_bh2walk
root -l -b -q -e '.L btof-runsummary.cc+' \
  -e 'btof_runsummary("chk", "fit_runs.txt", "btof_runs")'
```

## Status

Checked by rerunning the analyzer with the per-run confs (185 runs,
`result/btof_runs.pdf`):

- TRIG-C pion (runs with error < 0.05 ns): mean −0.005 ns, rms 0.032 ns (95 runs, without
  2263–2372). In 2263–2372 it is at +0.12 ns (26 runs): the biased TRIG-C pion of that
  trigger setting, while the kaons are at −5.135 ns as in the other 735 runs.
- Kaon peak RMS over the BHT segments: median 0.080 → 0.015 ns.
- Kaon btof against BH2 dE: flat within 0.09 ns.
- 735_8: TRIG-C pion −0.08 to +0.04 ns, kaon RMS over segments 0.07 → 0.01 ns.
- Nov 2026, 735 MeV/c (40 runs): D = −5.135 (735_1, 735_2:
  too few TRIG-C pions per run, the Nov 2025 value), −5.167, −5.149, −5.135 ns (735_3–5).
  Kaon peak −5.127 to −5.173 ns in all runs with a kaon fit, TRIG-C pion −0.001 ± 0.022 ns
  (19 runs with error < 0.05 ns), kaon RMS over segments median 0.011 ns.
  4316, 4321, 4324, 4414 and 4457 take c(run) from the nearest run (few kaons, or a kaon
  peak wider than 0.5 ns in 4414).

Open:

- 92 of 270 runs take c(run) from the nearest run (`how` column of the run table):
  - 81 with raw data still on HSM tape (stage request pending);
  - 4 with empty raw files (2285–2287, 2387);
  - 7 short runs with too few kaons, or whose kaon fit is wider than 0.5 ns (3772,
    Beam trigger).
- The analyzer prints so much in the second half of run 2718 that batch jobs exceed the
  200 MB output limit. Its last four parts were rerun with stdout discarded.
