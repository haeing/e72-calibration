# BHT time offsets (beam TOF) per run

btof = BHT CMeanTime − BH2 CTime0. **BH2 is the reference and is not changed**; the BHT
time offsets (HDPRM, BHT TDC p0) are set run by run so that

- the kaon btof peak is the same in every BHT segment, and
- the pion btof peak is at 0.

## What was found

- Relative to the trigger, BH2 MeanTime and BHT move run by run, with a saw-tooth shape:
  0.5–1 ns within a run list, +1.2 ns in 2600–2800. BHT moves more than BH2. The
  difference, i.e. the kaon btof, moves by 0.3–0.5 ns within a run list. The pion
  (TRIG-C) moves with it, while kaon − pion stays fixed within a beam momentum (run-to-run
  sd 0.03 ns). So a per-run BHT offset is needed.
- The kaon peak is narrow (σ ≈ 0.25 ns) and, after the per-period segment alignment, the
  same in every BHT segment (RMS over segments ≈ 0.02 ns).
- Pions of the BAC-vetoed triggers (TRIG-A/B/D) must not be used as the timing reference:
  - Most of them are pions that escaped the BAC veto. They are biased in time, by up to
    −1 ns depending on the BHT/BH2 segment.
  - The BH2 ADC (one gate per event) does not belong to hits off the trigger time, so
    their walk correction is wrong.
  - The pion reference is TRIG-C (no BAC veto), with one BH2 entry on time (|MeanTime| <
    1.5 ns).
- BH2 walk (HDPHC) is refit (`bh2-walk.cc`, installed as `HodoPHCParam_bh2walk`; BHT walk
  is kept):
  - With the old walk the kaon btof fell by 0.23 ns from BH2 dE 0.7 to 3.1. After the
    refit it is flat within 0.09 ns (10 runs of all beam momenta, validated output).
  - The fit is made on the BH2 mean time (t_U + t_D)/2, which does not depend on the hit
    position along the slab. A fit of each side alone takes the position dependence of
    t_U and dE_U into the walk. It made the btof slope larger (0.28 → 0.44 ns).
  - The mean time fixes only the sum of the U and D walks, so U and D share p0 and p1
    per segment. p2 keeps the mean correction of the sample, so BH2 Time0 does not move
    on average.
  - Sample: the trigger particle only (one BH2 entry, |MeanTime| < 1.5 ns), because the
    BH2 ADC (one gate per event) belongs to it. Kaons of all triggers and TRIG-C pions
    together cover BH2 dE 0.2–4.
  - Fitted per period, the walk curves agree within 0.05 ns (`result/walk/stability.txt`),
    so one fit over all periods is used. Segments 0–2 and 10–14 have few beam particles
    and keep the old values.
  - The BHT dE (from TOT) is the same for pions and kaons (1.0, rms 0.08), so the BHT
    walk cannot be refit from them. The kaon btof is flat against BHT dE in 0.9–1.2.

| beam momentum | kaon − pion (TRIG-C) [ns] |
|---|---|
| 715 | −5.44 ~ −5.45 |
| 735 (2263–2388) | −5.25 |
| 735 (2408–2487) | −5.16 |
| 755 | −4.92 |

## Time resolution (`result/resolution/`)

### Three counters with HS off (`htof-three.cc`, `UserBtofHtof.cc`; `result/resolution/hsoff/`)

With HS off the beam goes straight to HTOF and hits one segment (19, and 20 next to it).
The path is the same for every event. Beam pions (β ≈ 1) carry almost no momentum spread
into the times (0.01 ns per 1 % at 0.7 GeV/c).

- **Data:** runs 2570, 2581 (−735 MeV/c, pbar trigger) and 2589 (−715 MeV/c, pbar
  trigger).
  - Analyzer: `bin/BtofHtof` (`UserBtofHtof.cc`, BtofCheck + HTOF), with the refit BH2
    walk.
  - Events:
    - one BH2 hit, with MeanTime in T0_Time (−5 to 5 ns);
    - exactly one BHT entry within ±0.8 ns of the pion peak of t_BHT − t_BH2;
    - exactly one HTOF hit in the beam segment, with t_HTOF − t_BH2 within ±2.5 ns of
      its peak;
    - segment pairs with ≥ 30 events.
    - The windows are drawn on pages 2–3 of the PDFs.
- **HTOF:** the analysis HDPRM has no HTOF calibration. The TDC offsets and ADC
  pedestal/MIP of `HodoParam_0` are applied, and the walk of the beam segment is fitted
  on the mean time (as for BH2).
- **Method:** the three pair time differences BH2 − BHT, HTOF − BH2 and HTOF − BHT, with
  the means per segment pair removed. Each pair width is the sum of two resolutions
  (σ²(BH2 − BHT) = σ_BH2² + σ_BHT², ...). Solving the three equations:
  - σ_BH2² = [σ²(BH2 − BHT) + σ²(HTOF − BH2) − σ²(HTOF − BHT)]/2
  - and the same for BHT and HTOF.
  - It equals −cov(BH2 − BHT, HTOF − BH2), which is how `htof-three.cc` computes it.
  - Gaussian cores on the same events: 3σ cuts, variances corrected for the cut.
  - Pair widths per run: `result/resolution/hsoff/summary.txt`.

| run | HTOF seg | Counts | σ_BH2 | σ_BHT | σ_HTOF [ns] |
|---|---|---|---|---|---|
| 2570 | 19 | 48660 | 0.071 | 0.179 | 0.191 |
| 2570 | 20 | 20701 | 0.077 | 0.184 | 0.185 |
| 2581 | 19 | 31495 | 0.067 | 0.236 | 0.195 |
| 2581 | 20 | 27994 | 0.071 | 0.244 | 0.190 |
| 2589 | 19 | 75659 | 0.063 | 0.249 | 0.198 |
| 2589 | 20 | 69428 | 0.072 | 0.256 | 0.190 |

- **BH2:** 0.063–0.077 ns for pions (BH2 dE ≈ 1 MIP), the same in the three runs.
- **HTOF:** 0.19–0.20 ns (one beam segment), the same in the three runs.
- **BHT:** depends on the run.
  - 0.18 ns in 2570 and 0.24–0.26 ns in the pbar-trigger runs 2581/2589.
  - The pion btof is wider there as a whole (0.26–0.27 vs 0.19 ns).
  - It does not depend on the BHT multiplicity or the BHT dE. The cause is not known
    (BHT running condition?).
- **e/μ:** the pion sample may hold e and μ, which arrive 0.5 and 0.2 ns earlier over
  BHT–BH2. They would widen BH2 − BHT and HTOF − BHT and make σ_BH2 come out low. No second
  peak is seen in the btof of 2570.

## Method

shift(run, seg) = S(period, seg) + c(run). The period is the run list of
`tpc-calib/physics-runs/runs.tsv`.

0. `bh2-walk.cc`: BH2 walk (above). The BtofCheck below is run with it.
1. `UserBtofCheck.cc`: the analyzer user code (copy of `usr/UserBtofCheck.cc`, build
   `bin/BtofCheck`).
   - Histograms: btof vs BHT and BH2 segment.
   - Tree `btof`: only events with a pion-like pair. It holds the BHT and BH2 U/D times
     before and after the walk correction, the dE, the BH2 MeanTime/CTime0 and the
     trigger flags.
2. `bht-offset.cc` (per period, odd runs of the list): S(period, seg).
   - The kaon peak of each BHT segment is moved to the median kaon peak.
   - One shift for all segments puts the TRIG-C pion peak at 0.
   - Output: `result/period/offset_<list>.txt` and `.pdf`.
3. `btof-runcheck.cc` (per run): applies S to the tree of the run. Since only the BHT
   offsets change, this is the same as rerunning the analyzer. It gives:
   - the kaon peaks (per segment and all segments) and the TRIG-C pion peak, before and
     after;
   - the BH2 MeanTime/CTime0 and BHT kaon times relative to the trigger.
4. `make-run-params.py`: c(run) = D(period) − K(run).
   - K(run) is the kaon peak of the run after S.
   - D(period) is kaon − pion, averaged over the runs of the period (fallback: the value of
     the beam momentum).
   - Writes, in the analyzer:
     - `param/HDPRM/HodoParam_btof3_run0NNNN`
     - `param/conf/analyzer_e72_btof3_run0NNNN.conf` (the r2 conf of the run with HDPRM
       and HDPHC replaced)
     - `runmanager/runlist/btofcheck-btof3.yml`
   - The run table goes to `result/run_offsets_btof3.tsv`.
5. `btof-runsummary.cc`: run-by-run PDF (`result/btof_runs_*.pdf`): pion, kaon, kaon RMS over
   segments, and the BH2/BHT times relative to the trigger.

```
INC='gSystem->AddIncludePath("-I/group/had/sks/Users/haein/work/e72/ana/e72/include")'
root -l -b -q -e "$INC" -e '.L bht-offset.cc+' \
  -e 'bht_offset("E72Physics_735_2.fit", "offset_735_2", "param/HDPRM/HodoParam_tpchit_test")'
root -l -b -q -e "$INC" -e '.L btof-runcheck.cc+' \
  -e 'btof_runcheck("run02290_BtofCheck.root", "offset_735_2.txt", "chk/run02290.chk")'
root -l -b -q -e "$INC" -e '.L bh2-walk.cc+' \
  -e 'bh2_walk("all.fit", "bh2walk_all", "param/HDPHC/HodoPHCParam_02293", "", "run_offsets_btof2.tsv")'
python3 make-run-params.py btof3 <offsetDir> chk <out> param/HDPRM/HodoParam_tpchit_test HodoPHCParam_bh2walk
root -l -b -q -e '.L btof-runsummary.cc+' -e 'btof_runsummary("chk", "fit_runs.txt", "btof_runs")'
```

## Status

Validated by rerunning the analyzer with the per-run confs (btofcheck-btof3, 171 runs;
`result/btof_runs_btof3.pdf`, gray before, red after):

- TRIG-C pion: mean +0.001 ns, rms 0.053 ns (111 runs with error < 0.05 ns).
- Kaon peak RMS over the BHT segments: median 0.080 → 0.015 ns (max 0.034).
- BH2 dE: the kaon btof is flat within 0.09 ns.

See `result/`. Runs whose raw data are still on HSM tape have no BtofCheck output yet. They take
c(run) from the nearest run (`how` column of the run table) until they are processed.
735_8 (3772–3781) has no kaon peak and is not done.
